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
    # Equalized library depth / median-of-ratios (size factors ~1.0, std ~ 0)
    df = pd.DataFrame({c: base for c in cols})
    prov = verify_matrix_numeric_provenance(df, declared_scale=InputScale.FRACTIONAL_ESTIMATED_COUNTS)
    assert prov.is_already_library_normalized is True
    assert any("already library-size-normalized" in c for c in prov.provenance_conflicts)
    rep = assess_replication_and_design(_bio_meta(n_bio_per_arm=3))
    dec = select_statistical_method(prov, rep)
    assert dec.selected_method == StatisticalMethodChoice.LIMMA_TREND
    assert dec.is_training_eligible is True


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
    dec_unk = select_statistical_method(prov_unk, _bio_meta_ok := assess_replication_and_design(_bio_meta(n_bio_per_arm=2)))
    assert dec_unk.selected_method == StatisticalMethodChoice.BLOCKED_NEEDS_USER_INPUT
    assert dec_unk.requires_user_input is True
