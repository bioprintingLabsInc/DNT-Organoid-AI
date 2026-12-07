"""Regression tests preventing Stage 8A metadata loss across all supported input routes."""

from src.differential_expression.models import (
    ContrastStatus,
    DifferentialExpressionContrastResult,
    GeneDifferentialExpressionResult,
)
from src.features.cross_study.registry import build_condition_gene_response_registry
from src.features.cross_study.serialization import (
    CANONICAL_LONG_COLUMNS,
    export_registry_to_dataframe,
)


def _make_contrast(
    study_id: str,
    contrast_id: str,
    agent_name: str,
    dose: str | None,
    dose_unit: str | None,
    duration: str | None,
    duration_unit: str | None,
    dev_stage: str | None,
    result_notes: str = "",
) -> DifferentialExpressionContrastResult:
    gene = GeneDifferentialExpressionResult(
        canonical_gene_id="ENSG00000000003",
        approved_symbol="TSPAN6",
        base_mean=123.45,
        log2_fold_change=-1.25,
        lfc_standard_error=0.25 if "limma_trend" not in result_notes else None,
        wald_statistic=-5.0,
        p_value=1e-6,
        adjusted_p_value_bh=1e-4,
        result_status="OK",
        result_notes=result_notes,
    )
    return DifferentialExpressionContrastResult(
        contrast_id=contrast_id,
        study_id=study_id,
        experiment_id=f"exp_{study_id}_01",
        cohort_id=f"cohort_{study_id}",
        relationship_id=f"rel_{contrast_id}",
        treatment_condition_id="cond_trt",
        matched_control_condition_ids=("cond_ctrl",),
        treatment_sample_ids=("GSM1", "GSM2", "GSM3"),
        control_sample_ids=("GSM4", "GSM5", "GSM6"),
        treatment_biological_replicate_ids=("R1", "R2", "R3"),
        control_biological_replicate_ids=("R4", "R5", "R6"),
        treatment_replicate_count=3,
        control_replicate_count=3,
        agent_name=agent_name,
        agent_identifier=agent_name,
        concentration_or_dose=dose,
        concentration_or_dose_unit=dose_unit,
        exposure_duration=duration,
        exposure_duration_unit=duration_unit,
        developmental_age_or_stage_at_exposure=dev_stage,
        biological_source_ids=("src_1",),
        organoid_context_ids=("ctx_organoid",),
        gene_results=(gene,),
        status=ContrastStatus.ELIGIBLE,
    )


def test_stage8a_preserves_full_metadata_across_all_routes():
    raw_contrast = _make_contrast(
        study_id="GSE_RAW",
        contrast_id="c_raw",
        agent_name="Valproic Acid",
        dose="200.0",
        dose_unit="uM",
        duration="48.0",
        duration_unit="hours",
        dev_stage="Day 14",
    )
    limma_contrast = _make_contrast(
        study_id="GSE_LIMMA",
        contrast_id="c_limma",
        agent_name="Rotenone",
        dose="10.0",
        dose_unit="nM",
        duration="24.0",
        duration_unit="hours",
        dev_stage="Day 28",
        result_notes="analysis_method=limma_trend;test_statistic_type=moderated_t",
    )
    sc_contrast = _make_contrast(
        study_id="GSE_SC",
        contrast_id="c_sc",
        agent_name="Lead Acetate",
        dose="1.0",
        dose_unit="uM",
        duration=None,  # genuinely missing must stay None/NaN
        duration_unit=None,
        dev_stage="Day 42",
    )

    cmeta_map = {
        "c_raw": {
            "model_type": "Cortical Organoid",
            "cell_type": "Neural Progenitor",
            "donor_id": "Donor_A",
            "cell_line": "H9",
            "analysis_method": "deseq2_wald",
            "test_statistic_type": "wald",
        },
        "c_limma": {
            "model_type": "BrainSphere",
            "cell_type": "iPSC-derived neurons",
            "donor_id": "Donor_B",
            "cell_line": "iPSC_B",
            "analysis_method": "limma_trend",
            "test_statistic_type": "moderated_t",
        },
        "c_sc": {
            "model_type": "Forebrain Organoid",
            "cell_type": "Whole-organoid pseudobulk",
            "donor_id": None,
            "cell_line": "Line_C",
            "analysis_method": "deseq2_wald",
            "test_statistic_type": "wald",
        },
    }

    reg = build_condition_gene_response_registry(
        [raw_contrast, limma_contrast, sc_contrast],
        contrast_metadata_map=cmeta_map,
    )
    df = export_registry_to_dataframe(reg)

    for col in [
        "compound_name",
        "dose_value",
        "dose_unit",
        "exposure_duration",
        "exposure_duration_unit",
        "developmental_stage",
        "model_type",
        "cell_type",
        "donor_id",
        "cell_line",
        "analysis_method",
        "test_statistic_type",
    ]:
        assert col in CANONICAL_LONG_COLUMNS
        assert col in df.columns

    by_cid = {row["contrast_id"]: row for _, row in df.iterrows()}

    assert by_cid["c_raw"]["compound_name"] == "Valproic Acid"
    assert by_cid["c_raw"]["dose_value"] == 200.0
    assert by_cid["c_raw"]["dose_unit"] == "uM"
    assert by_cid["c_raw"]["exposure_duration"] == 48.0
    assert by_cid["c_raw"]["exposure_duration_unit"] == "hours"
    assert by_cid["c_raw"]["model_type"] == "Cortical Organoid"
    assert by_cid["c_raw"]["cell_type"] == "Neural Progenitor"
    assert by_cid["c_raw"]["donor_id"] == "Donor_A"
    assert by_cid["c_raw"]["cell_line"] == "H9"
    assert by_cid["c_raw"]["analysis_method"] == "deseq2_wald"
    assert by_cid["c_raw"]["test_statistic_type"] == "wald"
    assert by_cid["c_raw"]["log2_fold_change"] == -1.25

    assert by_cid["c_limma"]["analysis_method"] == "limma_trend"
    assert by_cid["c_limma"]["test_statistic_type"] == "moderated_t"
    assert by_cid["c_limma"]["cell_type"] == "iPSC-derived neurons"

    assert by_cid["c_sc"]["analysis_method"] == "deseq2_wald"
    assert by_cid["c_sc"]["cell_line"] == "Line_C"
    # Genuinely missing duration and donor_id remain missing (None/NaN), never fabricated
    import pandas as pd
    assert pd.isna(by_cid["c_sc"]["donor_id"])
    assert pd.isna(by_cid["c_sc"]["exposure_duration"])
