"""Realistic end-to-end and deliberate-failure tests for permanent metadata integrity."""

from __future__ import annotations

from dataclasses import replace
from pathlib import Path
import pandas as pd
import pytest

from src.differential_expression.design import DesignResolver
from src.differential_expression.models import ContrastStatus as DEContrastStatus
from src.differential_expression.models import DifferentialExpressionContrastResult, GeneDifferentialExpressionResult
from src.features.cross_study.qc import audit_registry_qc
from src.features.cross_study.registry import build_condition_gene_response_registry
from tests.pipeline.test_orchestrator import _mock_gsea_runner as _mock_gsea
from src.metadata.mapper import CanonicalMetadataMapper, RawSampleRecord, StudyContext
from src.pipeline.models import AnalysisRunConfig, StageStatus
from src.pipeline.orchestrator import run_governed_pipeline
from src.response_builder.models import ContrastStatus, MolecularResponseContrast


def _vr(val: object, status: str = "reported") -> dict:
    return {
        "original_value": val,
        "normalized_value": val,
        "value_status": status,
        "assertion_provenance_ids": ["prov_1"] if status == "reported" else [],
    }


def _realistic_canonical_metadata(
    study_id: str,
    input_format: str,
    asset_path: Path,
    *,
    exposure_age: str | None = "Day 14",
    collection_age_trt: str = "Day 21",
    collection_age_ctrl: str = "Day 21",
    batch_trt: list[str] | None = None,
    batch_ctrl: list[str] | None = None,
    bio_src_trt: list[str] | None = None,
    bio_src_ctrl: list[str] | None = None,
    bio_reps_trt: list[str | None] | None = None,
    bio_reps_ctrl: list[str | None] | None = None,
    combo_exposure: bool = False,
) -> dict:
    ctrl_ids = ["GSM_C1", "GSM_C2", "GSM_C3"]
    trt_ids = ["GSM_T1", "GSM_T2", "GSM_T3"]
    r_ctrl = bio_reps_ctrl if bio_reps_ctrl is not None else [f"rep_c_{i+1}" for i in range(3)]
    r_trt = bio_reps_trt if bio_reps_trt is not None else [f"rep_t_{i+1}" for i in range(3)]
    b_ctrl = bio_src_ctrl or ["H9"] * 3
    b_trt = bio_src_trt or ["H9"] * 3

    recs = []
    for i, sid in enumerate(ctrl_ids):
        attrs = {
            "condition": "control",
            "control_type": "vehicle",
            "compound": "DMSO",
            "dose": "0.0",
            "dose_unit": "uM",
            "duration": "72",
            "duration_unit": "hours",
            "stage": collection_age_ctrl,
            "species": "Homo sapiens",
            "cell_line": b_ctrl[i],
            "organoid": "forebrain organoid",
            "region": "3D cortical",
            "replicate": r_ctrl[i] if r_ctrl[i] is not None else "",
        }
        recs.append(RawSampleRecord(sample_id=sid, attributes=attrs, source_file="meta.csv", source_locator=f"ctrl_{i+1}"))

    for i, sid in enumerate(trt_ids):
        attrs = {
            "condition": "treatment",
            "compound": "Valproic Acid",
            "dose": "1000.0",
            "dose_unit": "uM",
            "duration": "72",
            "duration_unit": "hours",
            "stage": collection_age_trt,
            "species": "Homo sapiens",
            "cell_line": b_trt[i],
            "organoid": "forebrain organoid",
            "region": "3D cortical",
            "replicate": r_trt[i] if r_trt[i] is not None else "",
        }
        recs.append(RawSampleRecord(sample_id=sid, attributes=attrs, source_file="meta.csv", source_locator=f"trt_{i+1}"))

    ctx = StudyContext(
        study_id=study_id,
        source_type="public",
        study_title=f"Study {study_id}",
        experiment_id=f"exp_{study_id}_01",
    )
    meta, _ = CanonicalMetadataMapper(target_dose_unit="uM", target_duration_unit="h").map_study(
        ctx, recs, source_reference="meta.csv"
    )
    prov_id = meta["studies"][0]["study_title"]["assertion_provenance_ids"][0]
    def _vrep(val: object, status: str = "reported") -> dict:
        return {
            "original_value": val,
            "normalized_value": val,
            "value_status": status,
            "assertion_provenance_ids": [prov_id] if status == "reported" else [],
        }

    meta["input_data_assets"][0]["input_data_format"] = _vrep(input_format)
    meta["input_data_assets"][0]["source_file_identifier_or_reference"] = _vrep(str(asset_path))

    # Set exposure_age explicitly (distinct from collection_age; or unknown when None)
    for exp in meta.get("exposures", []):
        if isinstance(exp, dict):
            exp["developmental_age_or_stage_at_exposure"] = _vrep(
                exposure_age, "reported" if exposure_age is not None else "unknown"
            )

    if combo_exposure:
        trt_cids = [
            c["condition_id"] for c in meta.get("conditions", [])
            if c.get("treatment_control_status", {}).get("normalized_value") == "treatment"
        ]
        if trt_cids:
            meta["exposures"].append({
                "exposure_id": "exp_combo_2",
                "condition_id": trt_cids[0],
                "exposure_scope": "condition_planned",
                "agent_name": _vrep("Chlorpyrifos"),
                "agent_identifier": _vrep("CHEBI:38534"),
                "concentration_or_dose": _vrep(10.0),
                "concentration_or_dose_unit": _vrep("uM"),
                "vehicle": _vrep("DMSO"),
                "developmental_age_or_stage_at_exposure": _vrep(
                    exposure_age, "reported" if exposure_age is not None else "unknown"
                ),
                "exposure_duration": _vrep(72.0),
                "exposure_duration_unit": _vrep("h"),
                "metadata_validation_status": "not_validated",
            })

    # Optional batch annotations or missing replicate overrides
    ctrl_idx = 0
    trt_idx = 0
    for s in meta.get("samples", []):
        sid = s.get("sample_id")
        if sid in ctrl_ids:
            if batch_ctrl:
                s["experimental_batch_id"] = _vrep(batch_ctrl[ctrl_idx])
            if bio_reps_ctrl is not None and bio_reps_ctrl[ctrl_idx] is None:
                s["biological_replicate_id"] = _vrep(None, "missing_not_reported")
            ctrl_idx += 1
        elif sid in trt_ids:
            if batch_trt:
                s["experimental_batch_id"] = _vrep(batch_trt[trt_idx])
            if bio_reps_trt is not None and bio_reps_trt[trt_idx] is None:
                s["biological_replicate_id"] = _vrep(None, "missing_not_reported")
            trt_idx += 1

    return meta


def test_limma_trend_preserves_model_cell_line_donor_and_separate_ages(tmp_path: Path) -> None:
    """E2E limma_trend where exposure_age is unknown and collection_age is on samples[]."""
    tpm_path = tmp_path / "tpm.tsv"
    pd.DataFrame({
        "gene_id": ["ENSG00000000003", "ENSG00000000005", "ENSG00000000419"],
        "GSM_C1": [2.0, 4.0, 5.0],
        "GSM_C2": [2.1, 4.1, 5.1],
        "GSM_C3": [1.9, 3.9, 4.9],
        "GSM_T1": [5.0, 4.0, 5.0],
        "GSM_T2": [5.1, 4.1, 5.1],
        "GSM_T3": [4.9, 3.9, 4.9],
    }).to_csv(tpm_path, sep="\t", index=False)

    meta = _realistic_canonical_metadata(
        "GSE_LIMMA_AGE",
        "processed_expression_matrix",
        tpm_path,
        exposure_age=None,
        collection_age_trt="Day 21",
        collection_age_ctrl="Day 21",
        combo_exposure=True,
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

    cfg = AnalysisRunConfig(
        dataset_id="GSE_LIMMA_AGE",
        input_path=tpm_path,
        canonical_metadata=meta,
        output_base_dir=tmp_path / "runs",
        r_binary_path=r_bin,
        force_route="PROCESSED_EXPRESSION_PIPELINE",
        enable_processed_execution=True,
        enable_stage8c=True,
        enable_stage8d=True,
    )
    res = run_governed_pipeline(config=cfg, mock_gsea_runner=_mock_gsea)
    assert res.manifest.overall_status == StageStatus.PASSED
    # Assert Stage 8A & 8D passed even if we check exact fields
    assert res.stage_records["stage_3_metadata"].status == StageStatus.PASSED
    assert res.stage_records["stage_8a_cross_study"].status == StageStatus.PASSED
    assert res.stage_records["stage_8d_evidence"].status == StageStatus.PASSED

    reg_df = pd.read_csv(res.artifacts["condition_gene_response_registry.csv"])
    assert (reg_df["compound_name"] == "Valproic Acid + Chlorpyrifos").all()
    assert (reg_df["model_type"] == "forebrain organoid").all()
    assert (reg_df["cell_line"] == "H9").all()
    # Exposure age was unknown, collection age was Day 21 -> never substituted!
    assert reg_df["exposure_age"].isna().all()
    assert (reg_df["collection_age"] == "Day 21").all()
    assert (reg_df["analysis_method"] == "limma_trend").all()
    assert (reg_df["test_statistic_type"] == "moderated_t").all()


def test_published_deg_retains_published_method_and_biological_metadata(tmp_path: Path) -> None:
    deg_path = tmp_path / "pub_deg.csv"
    pd.DataFrame({
        "gene": ["ENSG00000000003", "ENSG00000000005"],
        "log2FoldChange": [1.5, -1.2],
        "pvalue": [0.001, 0.01],
        "padj": [0.01, 0.05],
    }).to_csv(deg_path, index=False)

    meta = _realistic_canonical_metadata("GSE_PUB_META", "differential_expression_table", deg_path)
    meta["published_analysis_method"] = "edgeR_qlf"
    meta["published_test_statistic_type"] = "quasi_likelihood_f"

    cfg = AnalysisRunConfig(
        dataset_id="GSE_PUB_META",
        input_path=deg_path,
        canonical_metadata=meta,
        output_base_dir=tmp_path / "runs",
        force_route="DIFFERENTIAL_EXPRESSION_PIPELINE",
        enable_deg_execution=True,
        enable_stage8c=True,
        enable_stage8d=True,
    )
    res = run_governed_pipeline(config=cfg, mock_gsea_runner=_mock_gsea)
    assert res.manifest.overall_status == StageStatus.PASSED

    de_df = pd.read_csv(res.artifacts["deseq2_results.csv"])
    assert (de_df["analysis_method"] == "edgeR_qlf").all()
    assert (de_df["test_statistic_type"] == "quasi_likelihood_f").all()

    reg_df = pd.read_csv(res.artifacts["condition_gene_response_registry.csv"])
    assert (reg_df["analysis_method"] == "edgeR_qlf").all()
    assert (reg_df["model_type"] == "forebrain organoid").all()
    assert (reg_df["cell_line"] == "H9").all()
    assert (reg_df["exposure_age"] == "Day 14").all()
    assert (reg_df["collection_age"] == "Day 21").all()


def test_deliberate_failures_cannot_pass(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    """Verify deliberate metadata, design, confounding, and QC failures are blocked/failed."""
    counts_path = tmp_path / "counts.tsv"
    pd.DataFrame({
        "gene_id": ["ENSG00000000003", "ENSG00000000005"],
        "GSM_C1": [100, 200], "GSM_C2": [110, 190], "GSM_C3": [105, 195],
        "GSM_T1": [300, 200], "GSM_T2": [310, 190], "GSM_T3": [305, 195],
    }).to_csv(counts_path, sep="\t", index=False)

    # 1. Missing biological replicate ID -> Stage 3B fails
    bad_rep_meta = _realistic_canonical_metadata(
        "GSE_BAD_REP", "raw_counts", counts_path, bio_reps_trt=["rep_t_1", None, "rep_t_3"]
    )
    res1 = run_governed_pipeline(
        AnalysisRunConfig(dataset_id="GSE_BAD_REP", input_path=counts_path, canonical_metadata=bad_rep_meta, output_base_dir=tmp_path / "r1", force_route="RAW_COUNT_PIPELINE")
    )
    assert res1.manifest.overall_status == StageStatus.FAILED
    assert res1.stage_records["stage_3b_metadata_integrity"].status == StageStatus.FAILED

    # 2. Developmental age mismatch (Day 14 vs Day 42) -> Stage 7A/7B blocked
    bad_age_meta = _realistic_canonical_metadata(
        "GSE_BAD_AGE", "raw_counts", counts_path, collection_age_trt="Day 14", collection_age_ctrl="Day 42"
    )
    res2 = run_governed_pipeline(
        AnalysisRunConfig(dataset_id="GSE_BAD_AGE", input_path=counts_path, canonical_metadata=bad_age_meta, output_base_dir=tmp_path / "r2", force_route="RAW_COUNT_PIPELINE")
    )
    assert res2.manifest.overall_status == StageStatus.BLOCKED
    assert res2.stage_records["stage_7a_contrasts"].status == StageStatus.BLOCKED

    # 3. Donor confounding, Batch confounding, and Technical Replicate inflation in DesignResolver
    donor_conf_meta = _realistic_canonical_metadata(
        "GSE_CONF_DONOR", "processed_expression_matrix", counts_path,
        bio_src_trt=["D1", "D1", "D1"], bio_src_ctrl=["D2", "D2", "D2"],
    )
    c_donor = MolecularResponseContrast(
        contrast_id="c_donor", study_id="GSE_CONF_DONOR", experiment_id="exp_1", cohort_id="coh_1",
        relationship_id="rel_1", treatment_condition_id="cond_trt", matched_control_condition_ids=("cond_ctrl",),
        treatment_sample_ids=("GSM_T1", "GSM_T2", "GSM_T3"), control_sample_ids=("GSM_C1", "GSM_C2", "GSM_C3"),
        treatment_biological_replicate_ids=("rep_t_1", "rep_t_2", "rep_t_3"),
        control_biological_replicate_ids=("rep_c_1", "rep_c_2", "rep_c_3"),
        biological_source_ids=("source_D1", "source_D2"), status=ContrastStatus.ELIGIBLE,
    )
    d_res = DesignResolver.resolve(c_donor, donor_conf_meta["samples"])
    assert d_res.status == ContrastStatus.BLOCKED
    assert any(f.rule_id == "treatment_source_confounding" for f in d_res.findings)

    batch_conf_meta = _realistic_canonical_metadata(
        "GSE_CONF_BATCH", "processed_expression_matrix", counts_path,
        batch_trt=["B1", "B1", "B1"], batch_ctrl=["B2", "B2", "B2"],
    )
    d_batch = DesignResolver.resolve(c_donor, batch_conf_meta["samples"])
    assert d_batch.status == ContrastStatus.BLOCKED
    assert any(f.rule_id == "treatment_batch_confounding" for f in d_batch.findings)

    dup_rep_meta = _realistic_canonical_metadata(
        "GSE_DUP_REP", "raw_count_matrix", counts_path, bio_reps_trt=["REP1", "REP1", "REP2"]
    )
    d_dup = DesignResolver.resolve(c_donor, dup_rep_meta["samples"])
    assert d_dup.status == ContrastStatus.NEEDS_REVIEW
    assert any(f.rule_id == "unresolved_technical_replicates" for f in d_dup.findings)

    # 4. Stage 8A QC catches dose/unit/compound/cell_line mismatch
    g = GeneDifferentialExpressionResult("ENSG00000000003", "TSPAN6", 100.0, 1.5, 0.2, 7.5, 1e-6, 1e-4, "OK")
    cr = DifferentialExpressionContrastResult(
        contrast_id="c1", study_id="S1", experiment_id="E1", cohort_id="C1", relationship_id="R1",
        treatment_condition_id="cond_trt", matched_control_condition_ids=("cond_ctrl",),
        treatment_sample_ids=("GSM_T1", "GSM_T2"), control_sample_ids=("GSM_C1", "GSM_C2"),
        treatment_biological_replicate_ids=("rep_t_1", "rep_t_2"), control_biological_replicate_ids=("rep_c_1", "rep_c_2"),
        treatment_replicate_count=2, control_replicate_count=2,
        agent_name="Valproic Acid", concentration_or_dose=1000.0, concentration_or_dose_unit="uM",
        biological_source_ids=("source_H9",), gene_results=(g,), status=DEContrastStatus.ELIGIBLE,
    )
    reg = build_condition_gene_response_registry([cr], contrast_metadata_map={"c1": {"cell_line": "H9", "model_type": "BrainSphere"}})
    cr_bad_unit = DifferentialExpressionContrastResult(
        contrast_id="c1", study_id="S1", experiment_id="E1", cohort_id="C1", relationship_id="R1",
        treatment_condition_id="cond_trt", matched_control_condition_ids=("cond_ctrl",),
        treatment_sample_ids=("GSM_T1", "GSM_T2"), control_sample_ids=("GSM_C1", "GSM_C2"),
        treatment_biological_replicate_ids=("rep_t_1", "rep_t_2"), control_biological_replicate_ids=("rep_c_1", "rep_c_2"),
        treatment_replicate_count=2, control_replicate_count=2,
        agent_name="Valproic Acid", concentration_or_dose=1000.0, concentration_or_dose_unit="mM",
        biological_source_ids=("source_H9",), gene_results=(g,), status=DEContrastStatus.ELIGIBLE,
    )
    qc_bad = audit_registry_qc(reg, [cr_bad_unit], contrast_metadata_map={"c1": {"cell_line": "WRONG_LINE"}})
    assert qc_bad.is_valid is False

    # 5. Stage 8D invalid QC must mark stage_8d_evidence FAILED (never PASSED)
    deg_path = tmp_path / "pub_fail8d.csv"
    pd.DataFrame({"gene": ["ENSG00000000003"], "log2FoldChange": [1.5], "pvalue": [0.001], "padj": [0.01]}).to_csv(deg_path, index=False)
    meta_8d = _realistic_canonical_metadata("GSE_FAIL8D", "differential_expression_table", deg_path)
    import src.pipeline.orchestrator as orch_mod
    orig_8d = orch_mod.build_stage8d_evidence_pipeline

    def _bad_8d(*args, **kwargs):
        ds_8d, orig_qc = orig_8d(*args, **kwargs)
        bad_qc = replace(orig_qc, is_valid=False, findings=("Forced QC failure",))
        return ds_8d, bad_qc

    monkeypatch.setattr(orch_mod, "build_stage8d_evidence_pipeline", _bad_8d)
    res_8d = run_governed_pipeline(
        AnalysisRunConfig(dataset_id="GSE_FAIL8D", input_path=deg_path, canonical_metadata=meta_8d, output_base_dir=tmp_path / "r8d", force_route="DIFFERENTIAL_EXPRESSION_PIPELINE", enable_deg_execution=True, enable_stage8c=True, enable_stage8d=True),
        mock_gsea_runner=_mock_gsea,
    )
    assert res_8d.stage_records["stage_8d_evidence"].status == StageStatus.FAILED
    assert res_8d.manifest.overall_status == StageStatus.FAILED
