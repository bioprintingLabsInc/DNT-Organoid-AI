"""Unit and edge-case tests for universal statistical method selection and replication safeguards."""

from __future__ import annotations

import numpy as np
import pandas as pd

from src.differential_expression.method_selector import (
    InputScale,
    ReplicateClassification,
    StatisticalMethodChoice,
    assess_replication_and_design,
    select_statistical_method,
    verify_matrix_numeric_provenance,
)


def _bio_meta(n_bio_per_arm: int = 3, tech_per_bio: int = 1, missing_bio: bool = False, batch_confounded: bool = False) -> dict:
    samples = []
    for arm, cid in (("ctrl", "c_ctrl"), ("trt", "c_trt")):
        for b in range(n_bio_per_arm):
            for t in range(tech_per_bio):
                sid = f"{arm}_b{b}_t{t}"
                rec = {
                    "sample_id": sid,
                    "condition_id": cid,
                    "biological_source_id": f"donor_{b}",
                    "sequencing_batch": f"B_{arm}" if batch_confounded else "B1",
                }
                if not missing_bio:
                    rec["biological_replicate_id"] = {"original_value": f"rep_{arm}_{b}", "normalized_value": f"rep_{arm}_{b}", "value_status": "reported"}
                else:
                    rec["biological_replicate_id"] = {"original_value": None, "value_status": "not_reported"}
                samples.append(rec)
    return {
        "samples": samples,
        "treatment_control_relationships": [
            {"relationship_id": "rel_1", "treatment_condition_ids": ["c_trt"], "matched_control_condition_ids": ["c_ctrl"]}
        ],
    }


def test_valid_integer_counts_selects_deseq2_wald() -> None:
    rng = np.random.default_rng(1)
    df = pd.DataFrame({s: rng.integers(10, 500, size=30) for s in ["ctrl_b0_t0", "ctrl_b1_t0", "ctrl_b2_t0", "trt_b0_t0", "trt_b1_t0", "trt_b2_t0"]})
    prov = verify_matrix_numeric_provenance(df, declared_scale=InputScale.RAW_INTEGER_COUNTS)
    rep = assess_replication_and_design(_bio_meta(n_bio_per_arm=3))
    dec = select_statistical_method(prov, rep, quantification_tool="featureCounts")
    assert dec.selected_method == StatisticalMethodChoice.DESEQ2_WALD
    assert dec.is_training_eligible is True
    assert dec.requires_user_input is False


def test_fractional_counts_selects_edger_or_voom_without_rounding() -> None:
    rng = np.random.default_rng(2)
    # Different library depths + fractional values
    cols = ["ctrl_b0_t0", "ctrl_b1_t0", "ctrl_b2_t0", "trt_b0_t0", "trt_b1_t0", "trt_b2_t0"]
    df = pd.DataFrame({c: rng.uniform(10.0, 200.0, size=30) * (i + 1) for i, c in enumerate(cols)})
    prov = verify_matrix_numeric_provenance(df, declared_scale=InputScale.FRACTIONAL_ESTIMATED_COUNTS)
    rep = assess_replication_and_design(_bio_meta(n_bio_per_arm=3))
    dec_salmon = select_statistical_method(prov, rep, quantification_tool="Salmon")
    assert dec_salmon.selected_method == StatisticalMethodChoice.EDGER_TMM_QLF
    assert dec_salmon.is_training_eligible is True
    dec_rsem = select_statistical_method(prov, rep, quantification_tool="RSEM")
    assert dec_rsem.selected_method == StatisticalMethodChoice.LIMMA_VOOM_MOR_V1

    # Declaring fractional counts as RAW_INTEGER_COUNTS triggers provenance conflict (never silent rounding)
    prov_mismatch = verify_matrix_numeric_provenance(df, declared_scale=InputScale.RAW_INTEGER_COUNTS)
    assert any("silent rounding is prohibited" in c for c in prov_mismatch.provenance_conflicts)


def test_already_normalized_matrix_routes_to_limma_trend() -> None:
    rng = np.random.default_rng(3)
    base = rng.uniform(20.0, 200.0, size=30)
    cols = ["ctrl_b0_t0", "ctrl_b1_t0", "ctrl_b2_t0", "trt_b0_t0", "trt_b1_t0", "trt_b2_t0"]
    df = pd.DataFrame({c: base for c in cols})
    rep = assess_replication_and_design(_bio_meta(n_bio_per_arm=3))

    # Provenance conflict (already normalized declared as unnormalized fractional) -> blocked
    prov_conflict = verify_matrix_numeric_provenance(df, declared_scale=InputScale.FRACTIONAL_ESTIMATED_COUNTS)
    assert prov_conflict.is_already_library_normalized is True
    assert any("already library-size-normalized" in c for c in prov_conflict.provenance_conflicts)
    dec_conflict = select_statistical_method(prov_conflict, rep)
    assert dec_conflict.selected_method == StatisticalMethodChoice.BLOCKED_NEEDS_USER_INPUT

    # Consistent normalized provenance -> routes cleanly to limma_trend
    prov_ok = verify_matrix_numeric_provenance(df, declared_scale=InputScale.NORMALIZED_CONTINUOUS)
    dec_ok = select_statistical_method(prov_ok, rep)
    assert dec_ok.selected_method == StatisticalMethodChoice.LIMMA_TREND
    assert dec_ok.is_training_eligible is True


def test_technical_replicates_only_excluded_from_supervised_training() -> None:
    df = pd.DataFrame({f"{arm}_b0_t{t}": [100.0] * 20 for arm in ("ctrl", "trt") for t in range(4)})
    prov = verify_matrix_numeric_provenance(df, declared_scale=InputScale.NORMALIZED_CONTINUOUS)
    rep = assess_replication_and_design(_bio_meta(n_bio_per_arm=1, tech_per_bio=4))
    assert rep.classification == ReplicateClassification.TECHNICAL
    dec = select_statistical_method(prov, rep)
    assert dec.selected_method == StatisticalMethodChoice.LIMMA_TREND
    assert dec.is_training_eligible is False
    assert dec.is_exploratory_only is True


def test_missing_biological_replicate_ids_requests_user_metadata() -> None:
    df = pd.DataFrame({f"{arm}_b{b}_t0": [100 + b] * 20 for arm in ("ctrl", "trt") for b in range(3)})
    prov = verify_matrix_numeric_provenance(df, declared_scale=InputScale.RAW_INTEGER_COUNTS)
    rep = assess_replication_and_design(_bio_meta(n_bio_per_arm=3, missing_bio=True))
    assert rep.classification == ReplicateClassification.UNKNOWN
    dec = select_statistical_method(prov, rep)
    assert dec.is_training_eligible is False
    assert dec.requires_user_input is True
    assert any("biological_replicate_id" in req for req in dec.missing_metadata_requests)


def test_batch_confounded_and_unknown_scale_blocked() -> None:
    df = pd.DataFrame({f"{arm}_b{b}_t0": [100 + b] * 20 for arm in ("ctrl", "trt") for b in range(2)})
    prov = verify_matrix_numeric_provenance(df, declared_scale=InputScale.RAW_INTEGER_COUNTS)
    rep_conf = assess_replication_and_design(_bio_meta(n_bio_per_arm=2, batch_confounded=True))
    dec_conf = select_statistical_method(prov, rep_conf)
    assert dec_conf.selected_method == StatisticalMethodChoice.BLOCKED_NEEDS_USER_INPUT
    assert dec_conf.is_training_eligible is False

    prov_unk = verify_matrix_numeric_provenance(pd.DataFrame(), declared_scale=InputScale.UNKNOWN)
    dec_unk = select_statistical_method(prov_unk, assess_replication_and_design(_bio_meta(n_bio_per_arm=2)))
    assert dec_unk.selected_method == StatisticalMethodChoice.BLOCKED_NEEDS_USER_INPUT
    assert dec_unk.requires_user_input is True


def test_e2e_orchestrator_executes_edger_tmm_limma_voom_and_blocks_conflicts(tmp_path) -> None:
    """End-to-end run_governed_pipeline execution with real R 4.4.3 for edgeR-TMM, limma-voom, and provenance blocking."""
    import json
    from src.pipeline.models import AnalysisRunConfig, StageStatus
    from src.pipeline.orchestrator import run_governed_pipeline
    from tests.pipeline.test_stage8_universal_corrections import _two_contrast_meta

    rng = np.random.default_rng(99)
    sids = ["GSM_C1", "GSM_C2", "GSM_C3", "GSM_T1", "GSM_T2", "GSM_T3", "GSM_L1", "GSM_L2", "GSM_L3"]
    genes = pd.read_csv("data/references/ensembl_human_genes_v112.tsv", sep="\t", nrows=30)["ensembl_gene_id"].tolist()

    # 1. Salmon fractional estimated counts -> executes real edgeR-TMM in R 4.4.3
    salmon_path = tmp_path / "salmon_frac.tsv"
    salmon_df = pd.DataFrame({"Geneid": genes})
    for idx, s in enumerate(sids):
        base = rng.uniform(30.0, 300.0, size=len(genes)) * (1.0 + 0.15 * idx)
        if s.startswith("GSM_T"):
            base[:5] *= 4.0
        salmon_df[s] = np.round(base, 3) + 0.37  # fractional
    salmon_df.to_csv(salmon_path, sep="\t", index=False)

    meta_salmon = _two_contrast_meta("E2E_SALMON", salmon_path)
    meta_salmon["processing_provenance"] = {
        "matrix_value_type": "estimated_counts",
        "is_log_transformed": False,
        "software_pipeline": "Salmon 1.10",
        "reference_annotation": "Ensembl 112",
    }
    from types import SimpleNamespace
    res_edger = run_governed_pipeline(
        AnalysisRunConfig(
            dataset_id="E2E_SALMON",
            input_path=salmon_path,
            canonical_metadata=meta_salmon,
            output_base_dir=tmp_path / "runs_edger",
            force_route="BULK_RAW_COUNT_PIPELINE",
            enable_stage8a=True,
            enable_stage8b=False,
            enable_stage8c=True,
            enable_stage8d=True,
        ),
        mock_gsea_runner=lambda *args, **kwargs: SimpleNamespace(
            go_results=[],
            kegg_results=[],
            statistically_eligible_universe=[],
            retained_non_entrez_genes=[],
            provenance=SimpleNamespace(
                gsea_parameters={"go_status": "EMPTY_NO_ENRICHMENT", "kegg_status": "EMPTY_NO_ENRICHMENT"},
                gene_reference_version="ensembl_v112",
            ),
        ),
    )
    assert res_edger.stage_records["stage_7b_deseq2"].status == StageStatus.PASSED
    assert res_edger.stage_records["stage_8a_cross_study"].status == StageStatus.PASSED
    assert res_edger.stage_records["stage_8c_pathway"].status == StageStatus.PASSED
    assert res_edger.stage_records["stage_8d_evidence"].status == StageStatus.PASSED
    ev_edger = json.loads(res_edger.artifacts["statistical_design_evidence.json"].read_text(encoding="utf-8"))
    assert ev_edger["contrasts"][0]["analysis_method"] == "edger_tmm_qlf"
    assert ev_edger["contrasts"][0]["test_statistic_type"] == "signed_sqrt_quasi_likelihood_f"
    assert ev_edger["contrasts"][0]["original_test_statistic_type"] == "quasi_likelihood_f"
    de_df = pd.read_csv(res_edger.artifacts["deseq2_results.csv"])
    assert (de_df["analysis_method"] == "edger_tmm_qlf").all()
    assert (de_df["test_statistic_type"] == "signed_sqrt_quasi_likelihood_f").all()
    assert (de_df["original_test_statistic"] >= 0).all()
    expected_signed = np.sign(de_df["log2_fold_change"]) * np.sqrt(de_df["original_test_statistic"])
    assert np.allclose(de_df["wald_statistic"], expected_signed, atol=1e-6)
    s8a_df = pd.read_csv(res_edger.artifacts["condition_gene_response_registry.csv"])
    assert (s8a_df["analysis_method"] == "edger_tmm_qlf").all()
    assert (s8a_df["test_statistic_type"] == "signed_sqrt_quasi_likelihood_f").all()

    # 2. featureCounts fractional counts (GSE324518 pattern) -> executes real limma-voom in R 4.4.3
    meta_fc = _two_contrast_meta("E2E_FC", salmon_path)
    meta_fc["processing_provenance"] = {
        "matrix_value_type": "estimated_counts",
        "is_log_transformed": False,
        "software_pipeline": "featureCounts v1.5.0-p3",
        "reference_annotation": "Ensembl 112",
    }
    res_voom = run_governed_pipeline(
        AnalysisRunConfig(
            dataset_id="E2E_FC",
            input_path=salmon_path,
            canonical_metadata=meta_fc,
            output_base_dir=tmp_path / "runs_voom",
            force_route="BULK_RAW_COUNT_PIPELINE",
            enable_stage8a=False,
            enable_stage8b=False,
            enable_stage8c=False,
            enable_stage8d=False,
        )
    )
    assert res_voom.stage_records["stage_7b_deseq2"].status == StageStatus.PASSED
    ev_voom = json.loads(res_voom.artifacts["statistical_design_evidence.json"].read_text(encoding="utf-8"))
    assert ev_voom["contrasts"][0]["analysis_method"] == "limma_voom_mor_v1"
    assert ev_voom["contrasts"][0]["test_statistic_type"] == "moderated_t"

    # 3. Already-normalized counts (equalized size factors) declared as raw counts -> BLOCKED by provenance conflict
    norm_path = tmp_path / "already_norm.tsv"
    base_vec = rng.uniform(40.0, 400.0, size=len(genes)) + 0.25
    norm_df = pd.DataFrame({"Geneid": genes, **{s: base_vec for s in sids}})
    norm_df.to_csv(norm_path, sep="\t", index=False)
    meta_norm = _two_contrast_meta("E2E_NORM_CONFLICT", norm_path)
    meta_norm["processing_provenance"] = {
        "matrix_value_type": "estimated_counts",
        "is_log_transformed": False,
        "software_pipeline": "Salmon 1.10",
        "reference_annotation": "Ensembl 112",
    }
    res_blk = run_governed_pipeline(
        AnalysisRunConfig(
            dataset_id="E2E_NORM_CONFLICT",
            input_path=norm_path,
            canonical_metadata=meta_norm,
            output_base_dir=tmp_path / "runs_blk",
            force_route="BULK_RAW_COUNT_PIPELINE",
            enable_stage8a=False,
            enable_stage8b=False,
            enable_stage8c=False,
            enable_stage8d=False,
        )
    )
    assert res_blk.stage_records["stage_7b_deseq2"].status == StageStatus.BLOCKED
    assert "already library-size-normalized" in res_blk.stage_records["stage_7b_deseq2"].warnings[0]

    # 4. Missing processing_provenance -> BLOCKED requesting clarification (never guesses from numbers alone)
    meta_missing_prov = _two_contrast_meta("E2E_MISSING_PROV", salmon_path)
    res_missing = run_governed_pipeline(
        AnalysisRunConfig(
            dataset_id="E2E_MISSING_PROV",
            input_path=salmon_path,
            canonical_metadata=meta_missing_prov,
            output_base_dir=tmp_path / "runs_missing",
            force_route="BULK_RAW_COUNT_PIPELINE",
            enable_stage8a=False,
            enable_stage8b=False,
            enable_stage8c=False,
            enable_stage8d=False,
        )
    )
    assert res_missing.stage_records["stage_7b_deseq2"].status == StageStatus.BLOCKED
