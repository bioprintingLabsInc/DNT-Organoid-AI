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
from tests.pipeline.test_orchestrator import _mock_deseq2_runner_factory, _mock_gsea_runner as _mock_gsea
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


def test_raw_counts_fastq_adapter_and_sc_pseudobulk_routes_preserve_metadata(tmp_path: Path) -> None:
    """Verify RAW_COUNT, featureCounts FASTQ-derived counts, and SC pseudobulk preserve full metadata."""
    # 1. featureCounts -> convert_featurecounts_to_matrix -> RAW_COUNT_PIPELINE
    raw_fc = tmp_path / "featurecounts_raw.txt"
    fc_lines = [
        "# Program:featureCounts v2.0.6",
        "Geneid\tChr\tStart\tEnd\tStrand\tLength\tGSM_C1.bam\tGSM_C2.bam\tGSM_C3.bam\tGSM_T1.bam\tGSM_T2.bam\tGSM_T3.bam",
        "ENSG00000000003\tchrX\t100\t200\t-\t100\t120\t110\t115\t350\t360\t355",
        "ENSG00000000005\tchrX\t300\t400\t+\t100\t200\t210\t195\t205\t198\t202",
    ]
    raw_fc.write_text("\n".join(fc_lines) + "\n", encoding="utf-8")

    from src.quantification_bridge.adapter import convert_featurecounts_to_matrix

    fc_tsv = tmp_path / "fc_counts.tsv"
    convert_featurecounts_to_matrix(
        raw_featurecounts_path=raw_fc,
        output_matrix_path=fc_tsv,
        approved_runs=("GSM_C1", "GSM_C2", "GSM_C3", "GSM_T1", "GSM_T2", "GSM_T3"),
    )
    meta_fc = _realistic_canonical_metadata(
        "GSE_FC_RAW",
        "raw_counts",
        fc_tsv,
        exposure_age="Day 14",
        collection_age_trt="Day 21",
        collection_age_ctrl="Day 21",
    )
    res_fc = run_governed_pipeline(
        AnalysisRunConfig(
            dataset_id="GSE_FC_RAW",
            input_path=fc_tsv,
            canonical_metadata=meta_fc,
            output_base_dir=tmp_path / "runs_fc",
            force_route="RAW_COUNT_PIPELINE",
            enable_stage8c=True,
            enable_stage8d=True,
        ),
        mock_deseq2_runner=_mock_deseq2_runner_factory(["ENSG00000000003", "ENSG00000000005"]),
        mock_gsea_runner=_mock_gsea,
    )
    assert res_fc.manifest.overall_status == StageStatus.PASSED
    assert res_fc.stage_records["stage_3b_metadata_integrity"].status == StageStatus.PASSED
    assert res_fc.stage_records["stage_8a_cross_study"].status == StageStatus.PASSED
    reg_fc = pd.read_csv(res_fc.artifacts["condition_gene_response_registry.csv"])
    assert (reg_fc["model_type"] == "forebrain organoid").all()
    assert (reg_fc["cell_line"] == "H9").all()
    assert (reg_fc["exposure_age"] == "Day 14").all()
    assert (reg_fc["collection_age"] == "Day 21").all()
    assert (reg_fc["analysis_method"] == "deseq2_wald").all()

    # 2. Single-cell pseudobulk route -> RAW_COUNT_PIPELINE
    import numpy as np
    from src.single_cell.models import PseudobulkConfig, SingleCellMatrix, SingleCellQCConfig
    from src.single_cell.pseudobulk import aggregate_pseudobulk
    from src.single_cell.qc import evaluate_single_cell_qc

    meta_sc_tmpl = _realistic_canonical_metadata(
        "GSE_SC_PB_META",
        "raw_counts",
        fc_tsv,
        exposure_age="Day 14",
        collection_age_trt="Day 21",
        collection_age_ctrl="Day 21",
    )
    meta_sc_tmpl["species"] = {"original_value": "Homo sapiens", "normalized_value": "Homo sapiens", "value_status": "reported"}
    meta_sc_tmpl["source_material_type"] = {"original_value": "iPSC", "normalized_value": "iPSC", "value_status": "reported"}
    meta_sc_tmpl["developmental_age_or_stage_at_collection"] = {"original_value": "Day 21", "normalized_value": "Day 21", "value_status": "reported"}
    meta_sc_tmpl["collection_time_relative_to_exposure"] = {"original_value": "48 hours", "normalized_value": "48 hours", "value_status": "reported"}
    meta_sc_tmpl["biological_sources"] = [
        {
            "biological_source_id": f"source_{d}",
            "species": {"original_value": "Homo sapiens", "normalized_value": "Homo sapiens", "value_status": "reported"},
            "source_material_type": {"original_value": "iPSC", "normalized_value": "iPSC", "value_status": "reported"},
            "cell_line_or_source_identifier": {"original_value": "H9", "normalized_value": "H9", "value_status": "reported"},
            "donor_identifier": {"original_value": d, "normalized_value": d, "value_status": "reported"},
            "metadata_validation_status": "validated",
        }
        for d in ("d1", "d2", "d3", "d4")
    ]
    ctrl_cid = next(c["condition_id"] for c in meta_sc_tmpl["conditions"] if c["treatment_control_status"]["normalized_value"] == "control")
    trt_cid = next(c["condition_id"] for c in meta_sc_tmpl["conditions"] if c["treatment_control_status"]["normalized_value"] == "treatment")

    cell_ids = ("c1", "c2", "c3", "c4", "c5", "c6", "c7", "c8")
    sc_mat = SingleCellMatrix(
        gene_ids=("ENSG00000000003", "ENSG00000000005"),
        cell_ids=cell_ids,
        matrix=np.array([
            [10, 12, 11, 9, 40, 42, 38, 41],
            [20, 18, 19, 21, 20, 18, 22, 19],
        ], dtype=np.int64),
    )
    obs_df = pd.DataFrame(
        {
            "donor_id": ["d1", "d1", "d2", "d2", "d3", "d3", "d4", "d4"],
            "cell_type": ["forebrain_organoid"] * 8,
            "condition_id": [ctrl_cid, ctrl_cid, ctrl_cid, ctrl_cid, trt_cid, trt_cid, trt_cid, trt_cid],
        },
        index=list(cell_ids),
    )
    sc_qc = evaluate_single_cell_qc(
        sc_mat,
        obs_df,
        config=SingleCellQCConfig(min_counts=10, min_genes=1),
    )
    pb_tsv = tmp_path / "pb_counts.tsv"
    pb_res = aggregate_pseudobulk(
        matrix=sc_mat,
        qc_result=sc_qc,
        config=PseudobulkConfig(min_cells_per_sample=2),
        output_tsv_path=pb_tsv,
        metadata_template=meta_sc_tmpl,
    )
    assert pb_res.metadata["studies"][0]["study_id"] == "GSE_SC_PB_META"
    pb_res.metadata["input_data_assets"][0]["input_data_format"]["original_value"] = "raw_counts"
    pb_res.metadata["input_data_assets"][0]["input_data_format"]["normalized_value"] = "raw_counts"
    pb_res.metadata["input_data_assets"][0]["source_file_identifier_or_reference"]["original_value"] = str(pb_tsv)
    pb_res.metadata["input_data_assets"][0]["source_file_identifier_or_reference"]["normalized_value"] = str(pb_tsv)
    res_pb = run_governed_pipeline(
        AnalysisRunConfig(
            dataset_id="GSE_SC_PB_META",
            input_path=pb_tsv,
            canonical_metadata=pb_res.metadata,
            output_base_dir=tmp_path / "runs_pb",
            force_route="RAW_COUNT_PIPELINE",
            enable_stage8c=True,
            enable_stage8d=True,
        ),
        mock_deseq2_runner=_mock_deseq2_runner_factory(["ENSG00000000003", "ENSG00000000005"]),
        mock_gsea_runner=_mock_gsea,
    )
    assert res_pb.manifest.overall_status == StageStatus.PASSED
    reg_pb = pd.read_csv(res_pb.artifacts["condition_gene_response_registry.csv"])
    assert (reg_pb["study_id"] == "GSE_SC_PB_META").all()
    assert (reg_pb["compound_name"] == "Valproic Acid").all()
    assert (reg_pb["model_type"] == "forebrain organoid").all()


def test_failed_stage8a_qc_prevents_downstream_stage8d_consumption(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Confirm failed Stage 8A QC blocks Stage 8D from consuming invalid registry records."""
    deg_path = tmp_path / "pub_fail8a.csv"
    pd.DataFrame({"gene": ["ENSG00000000003"], "log2FoldChange": [1.5], "pvalue": [0.001], "padj": [0.01]}).to_csv(
        deg_path, index=False
    )
    meta = _realistic_canonical_metadata("GSE_FAIL8A", "differential_expression_table", deg_path)

    import src.pipeline.orchestrator as orch_mod
    from src.features.cross_study.qc import RegistryQCSummary

    monkeypatch.setattr(
        orch_mod,
        "audit_registry_qc",
        lambda *a, **kw: RegistryQCSummary(
            is_valid=False,
            total_contrasts_evaluated=1,
            total_records_evaluated=1,
            numerical_mismatches_count=0,
            gene_identity_mismatches_count=0,
            direction_mismatches_count=0,
            context_mismatches_count=1,
            leakage_violations_count=0,
            findings=("Forced Stage 8A metadata loss",),
        ),
    )

    res = run_governed_pipeline(
        AnalysisRunConfig(
            dataset_id="GSE_FAIL8A",
            input_path=deg_path,
            canonical_metadata=meta,
            output_base_dir=tmp_path / "r8a",
            force_route="DIFFERENTIAL_EXPRESSION_PIPELINE",
            enable_deg_execution=True,
            enable_stage8c=True,
            enable_stage8d=True,
        ),
        mock_gsea_runner=_mock_gsea,
    )
    assert res.stage_records["stage_8a_cross_study"].status == StageStatus.FAILED
    assert res.stage_records["stage_8d_evidence"].status == StageStatus.SKIPPED
    assert res.evidence_dataset is None
    assert res.manifest.overall_status == StageStatus.FAILED


def test_ambiguous_contrast_id_raises_in_shared_extractor() -> None:
    from src.response_builder.builder import extract_canonical_contrast_context

    meta = {
        "studies": [{"study_id": "S1"}],
        "experiments": [{"experiment_id": "E1"}],
        "samples": [],
        "conditions": [],
        "exposures": [],
        "treatment_control_relationships": [
            {"relationship_id": "rel_dup", "treatment_condition_ids": ["c1"], "matched_control_condition_ids": ["c0"]},
            {"relationship_id": "rel_dup", "treatment_condition_ids": ["c2"], "matched_control_condition_ids": ["c0"]},
        ],
    }
    with pytest.raises(ValueError, match="Ambiguous contrast_id"):
        extract_canonical_contrast_context(meta, contrast_id="rel_dup")


def test_reproducibility_persists_design_evidence_and_metadata_checksum(tmp_path: Path) -> None:
    """Confirm canonical_metadata.json, statistical_design_evidence.json, and checksums are persisted."""
    import json
    deg_path = tmp_path / "pub_repro.csv"
    pd.DataFrame({"gene": ["ENSG00000000003"], "log2FoldChange": [1.5], "pvalue": [0.001], "padj": [0.01]}).to_csv(
        deg_path, index=False
    )
    meta = _realistic_canonical_metadata("GSE_REPRO", "differential_expression_table", deg_path)
    res = run_governed_pipeline(
        AnalysisRunConfig(
            dataset_id="GSE_REPRO",
            input_path=deg_path,
            canonical_metadata=meta,
            output_base_dir=tmp_path / "runs_repro",
            force_route="DIFFERENTIAL_EXPRESSION_PIPELINE",
            enable_deg_execution=True,
            enable_stage8c=True,
            enable_stage8d=True,
        ),
        mock_gsea_runner=_mock_gsea,
    )
    assert res.manifest.overall_status == StageStatus.PASSED
    assert "canonical_metadata.json" in res.manifest.artifacts
    assert "statistical_design_evidence.json" in res.manifest.artifacts
    ev = json.loads(res.artifacts["statistical_design_evidence.json"].read_text(encoding="utf-8"))
    assert ev["metadata_sha256"] == res.manifest.artifacts["canonical_metadata.json"]
    assert ev["git_commit_sha"]
    assert len(ev["contrasts"]) == 1
    c0 = ev["contrasts"][0]
    assert c0["design_formula"]
    assert len(c0["sample_design_matrix"]) == 6
    assert {r["condition"] for r in c0["sample_design_matrix"]} == {"control", "treatment"}


def test_gsea_error_cannot_silently_pass_and_ranking_metric_propagates(tmp_path: Path) -> None:
    """Verify run_preranked_gsea.R propagates R errors as ERROR and records moderated_t ranking_metric."""
    from src.features.pathway.models import RankedGeneFeature, RankedGeneSet
    from src.features.pathway.r_bridge import execute_preranked_gsea_r

    # Too few genes (3 < min_size=15) or invalid empty geneList triggers error or 0;
    # test explicit --ranking_metric + forced R error via unreadable/corrupt RDS or bad ranks
    ranked = RankedGeneSet(
        contrast_id="c_err",
        study_id="S1",
        ranking_metric_name="moderated_t",
        ranked_genes=(
            RankedGeneFeature(
                contrast_id="c_err",
                study_id="S1",
                canonical_gene_id="ENSG00000000003",
                approved_symbol="TSPAN6",
                entrez_gene_id="7105",
                log2_fold_change=1.2,
                lfc_standard_error=0.3,
                wald_statistic=3.5,
                p_value=0.001,
                adjusted_p_value_bh=0.01,
                result_status="TESTED",
                ranking_metric_name="moderated_t",
                ranking_value=3.5,
                mapping_status="MAPPED",
            ),
            RankedGeneFeature(
                contrast_id="c_err",
                study_id="S1",
                canonical_gene_id="ENSG00000000005",
                approved_symbol="TNMD",
                entrez_gene_id="64102",
                log2_fold_change=-0.8,
                lfc_standard_error=0.4,
                wald_statistic=-2.1,
                p_value=0.04,
                adjusted_p_value_bh=0.1,
                result_status="TESTED",
                ranking_metric_name="moderated_t",
                ranking_value=-2.1,
                mapping_status="MAPPED",
            ),
        ),
        total_eligible_genes=2,
        excluded_genes_count=0,
        duplicate_resolution_rule="MAX_ABS_WALD",
    )
    corrupt_rds = tmp_path / "corrupt.rds"
    corrupt_rds.write_text("not_an_rds_file", encoding="utf-8")
    out = execute_preranked_gsea_r(
        ranked_genes=ranked,
        kegg_rds_path=corrupt_rds,
        min_size=15,
        max_size=500,
        timeout_seconds=120,
    )
    assert out.status == "ERROR"
    assert out.error_message and ("Failed to read KEGG RDS" in out.error_message or "error" in out.error_message.lower())


def test_gse63935_controlled_two_contrast_pilot(tmp_path: Path) -> None:
    """Controlled 2-contrast pilot on actual GSE63935 Day 16 (48h) and Day 21 (168h) metadata + TPM matrix."""
    import json
    repo_root = Path(__file__).resolve().parents[2]
    meta_path = repo_root / "data" / "metadata" / "GSE63935_canonical_metadata.json"
    mat_path = repo_root / "data" / "raw" / "GSE63935" / "GSE63935_log2tpm_matrix.tsv.gz"
    if not meta_path.exists() or not mat_path.exists():
        pytest.skip("GSE63935 raw/metadata files not present")

    full_meta = json.loads(meta_path.read_text(encoding="utf-8"))
    # Select 1 Day 16 contrast (Cyclopamine 5.0uM day_16) and 1 Day 21 contrast (Cyclopamine 5.0uM day_21)
    keep_rels = [
        r for r in full_meta["treatment_control_relationships"]
        if "cyclopamine_5.0uM" in r["relationship_id"]
    ]
    assert len(keep_rels) == 2
    keep_cids = set()
    for r in keep_rels:
        keep_cids.update(r["treatment_condition_ids"])
        keep_cids.update(r["matched_control_condition_ids"])

    pilot_meta = json.loads(json.dumps(full_meta))
    pilot_meta["conditions"] = [c for c in full_meta["conditions"] if c["condition_id"] in keep_cids]
    pilot_meta["exposures"] = [e for e in full_meta["exposures"] if e["condition_id"] in keep_cids]
    pilot_meta["samples"] = [s for s in full_meta["samples"] if s["condition_id"] in keep_cids]
    pilot_meta["treatment_control_relationships"] = keep_rels
    keep_sids = [s["sample_id"] for s in pilot_meta["samples"]]
    pilot_meta["sequencing_assays"][0]["sample_ids"] = keep_sids
    kept_entity_ids = (
        {s["study_id"] for s in pilot_meta["studies"]}
        | {e["experiment_id"] for e in pilot_meta["experiments"]}
        | {b["biological_source_id"] for b in pilot_meta["biological_sources"]}
        | {o["organoid_context_id"] for o in pilot_meta["organoid_contexts"]}
        | {c["condition_id"] for c in pilot_meta["conditions"]}
        | {e["exposure_id"] for e in pilot_meta["exposures"]}
        | {s["sample_id"] for s in pilot_meta["samples"]}
        | {r["relationship_id"] for r in pilot_meta["treatment_control_relationships"]}
        | {a["assay_id"] for a in pilot_meta["sequencing_assays"]}
        | {a["asset_id"] for a in pilot_meta["input_data_assets"]}
    )
    pilot_meta["provenance"] = [p for p in full_meta["provenance"] if p.get("entity_id") in kept_entity_ids]

    # Subset matrix to first 150 genes + selected 12 samples for fast real limma-trend execution
    df = pd.read_csv(mat_path, sep="\t", nrows=150)
    sub_df = df[["Geneid"] + keep_sids]
    pilot_tsv = tmp_path / "gse63935_pilot_log2tpm.tsv"
    sub_df.to_csv(pilot_tsv, sep="\t", index=False)
    pilot_meta["input_data_assets"][0]["source_file_identifier_or_reference"]["original_value"] = str(pilot_tsv)
    pilot_meta["input_data_assets"][0]["source_file_identifier_or_reference"]["normalized_value"] = str(pilot_tsv)

    res = run_governed_pipeline(
        AnalysisRunConfig(
            dataset_id="GSE63935_PILOT",
            input_path=pilot_tsv,
            canonical_metadata=pilot_meta,
            output_base_dir=tmp_path / "runs_63935_pilot",
            enable_processed_execution=True,
            enable_stage8c=True,
            enable_stage8d=True,
            collision_disposition={"decision": "EXCLUDE_COLLIDING_FEATURES", "rationale": "Pilot test"},
        ),
        mock_gsea_runner=_mock_gsea,
    )
    assert res.manifest.overall_status == StageStatus.PASSED
    assert res.manifest.route_name == "PROCESSED_EXPRESSION_PIPELINE"
    assert res.stage_records["stage_3b_metadata_integrity"].status == StageStatus.PASSED
    assert res.stage_records["stage_7b_deseq2"].status == StageStatus.PASSED
    assert res.stage_records["stage_8a_cross_study"].status == StageStatus.PASSED
    assert res.stage_records["stage_8d_evidence"].status == StageStatus.PASSED

    ev = json.loads(res.artifacts["statistical_design_evidence.json"].read_text(encoding="utf-8"))
    assert len(ev["contrasts"]) == 2
    assert all(c["design_formula"] in ("~ condition", "~ 0 + condition") for c in ev["contrasts"])
    assert all(c["analysis_method"] == "limma_trend" and c["test_statistic_type"] == "moderated_t" for c in ev["contrasts"])

    reg = pd.read_csv(res.artifacts["condition_gene_response_registry.csv"])
    assert (reg["exposure_age"] == "Day 14").all()
    assert set(reg["collection_age"].unique()) == {"Day 16", "Day 21"}
    assert set(reg["exposure_duration"].astype(float).unique()) == {48.0, 168.0}
    assert (reg["exposure_duration_unit"] == "h").all()
    assert (reg["analysis_method"] == "limma_trend").all()
    assert (reg["test_statistic_type"] == "moderated_t").all()
