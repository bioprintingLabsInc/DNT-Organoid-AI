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
                    "stage": "Day 28",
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
                    "stage": "Day 28",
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
                    "stage": "Day 28",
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
                    "stage": "Day 28",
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
                    "stage": "Day 28",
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
                    "stage": "Day 28",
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
        c = contrast_dataset.contrasts[0]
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
        cr = DifferentialExpressionContrastResult(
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
            exposure_duration=c.exposure_duration,
            exposure_duration_unit=c.exposure_duration_unit,
            organoid_context_ids=c.organoid_context_ids,
            biological_source_ids=c.biological_source_ids,
            gene_results=tuple(results),
            excluded_genes=(),
            status=ContrastStatus.ELIGIBLE,
            total_input_genes_count=len(results),
        )
        return DifferentialExpressionDataset(
            status=BuildStatus.PASS,
            findings=(),
            contrast_results=(cr,),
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
                    "stage": "Day 28",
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
                    "stage": "Day 28",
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
