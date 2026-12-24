"""Automated governance & leakage-prevention regression tests for Stages 9-12."""
from __future__ import annotations

import json
from pathlib import Path
import pandas as pd
import pytest

from src.chemical_characterization.governance import (
    FORBIDDEN_LEAKAGE_COLUMNS,
    assert_no_label_leakage,
    load_governed_training_contrasts,
)
from src.features.coresponse.models import (
    BiologicalNetwork,
    EvidenceCategory,
    GeneNetworkEdge,
    InteractionNature,
    NetworkRelationshipType,
    PartitionAssignment,
    derive_edge_id,
)
from src.features.coresponse.partitioning import (
    filter_registry_by_training_partition,
    verify_partition_isolation,
)
from src.features.cross_study.models import (
    ConditionGeneResponseRecord,
    ConditionGeneResponseRegistry,
    CrossStudyStatus,
    EstimateStatus,
    ResponseDirection,
)

REPO_ROOT = Path(__file__).resolve().parents[2]
AUDIT_DIR = REPO_ROOT / "docs/results/scientific_audit/stage9_12_audit"
REGISTER_PATH = REPO_ROOT / "docs/results/scientific_audit/FINAL_271_COMPARISON_ACCEPTANCE_REGISTER.csv"


def _dummy_record(contrast_id: str, compound_id: str, compound_name: str, study_family_id: str) -> ConditionGeneResponseRecord:
    return ConditionGeneResponseRecord(
        canonical_ensembl_gene_id="ENSG000001",
        gene_symbol="TEST",
        study_id="GSE_TEST",
        study_family_id=study_family_id,
        independent_study_id=f"indep_{study_family_id}",
        experiment_id="exp_1",
        contrast_id=contrast_id,
        treatment_condition_id=f"{contrast_id}_trt",
        matched_control_condition_ids=(f"{contrast_id}_ctrl",),
        compound_id=compound_id,
        compound_name=compound_name,
        dose_value=1.0,
        dose_unit="uM",
        dose_original="1 uM",
        exposure_duration=24.0,
        exposure_duration_unit="h",
        developmental_stage="Day 21",
        model_type="brain_organoid",
        biological_source_ids=("src_1",),
        organoid_context_ids=("ctx_1",),
        treatment_replicate_count=3,
        control_replicate_count=3,
        treatment_sample_ids=("t1", "t2", "t3"),
        control_sample_ids=("c1", "c2", "c3"),
        treatment_biological_replicate_ids=("b1", "b2", "b3"),
        control_biological_replicate_ids=("cb1", "cb2", "cb3"),
        base_mean=100.0,
        log2_fold_change=1.2,
        log2_fold_change_se=0.2,
        wald_statistic=6.0,
        p_value=1e-4,
        adjusted_p_value=1e-3,
        response_direction=ResponseDirection.UP,
        estimate_status=EstimateStatus.OK,
        missing_reason=None,
        cross_study_status=CrossStudyStatus.SINGLE_STUDY_ONLY,
        source_stage="stage7",
        source_contrast_id=contrast_id,
        de_version="1.0.0",
        registry_version="1.0.0",
        input_hashes={},
    )


def test_stage9_consolidation_covers_26_datasets_242_comparisons_112_chemicals() -> None:
    idx_csv = AUDIT_DIR / "consolidated_242_comparisons_gene_pathway_index.csv"
    sum_json = AUDIT_DIR / "consolidated_242_gene_pathway_summary.json"
    assert idx_csv.exists() and sum_json.exists()

    df = pd.read_csv(idx_csv)
    summary = json.loads(sum_json.read_text(encoding="utf-8"))

    assert len(df) == 242
    assert df["dataset_id"].nunique() == 26
    assert df["canon_key"].nunique() == 112
    assert summary["active_datasets"] == 26
    assert summary["active_comparisons"] == 242
    assert summary["active_unique_chemicals"] == 112
    assert summary["excluded_or_pending_comparisons"] == 31
    assert summary["total_degs_fdr_05"] > 0
    assert summary["total_go_bp_sig_05"] > 0
    assert summary["total_kegg_sig_05"] > 0
    # Training must remain blocked while labels await team approval
    assert summary["label_approval_status"] == "PENDING_TEAM_APPROVAL"
    assert summary["training_ready"] is False


def test_stage9_governed_loader_excludes_31_non_eligible_contrasts() -> None:
    gov = load_governed_training_contrasts(REGISTER_PATH)
    assert len(gov) == 242
    assert set(gov["acceptance_decision"].unique()) <= {"ACCEPT", "ACCEPT_WITH_LIMITATIONS"}


def test_stage10_compound_and_study_family_isolation_prevents_leakage() -> None:
    r_train = _dummy_record("c_train", "CHEM_A", "ChemA", "FAM_TRAIN")
    r_mix_leak = _dummy_record("c_mix", "CHEM_A + CHEM_TEST", "ChemA + ChemTest", "FAM_TRAIN")
    r_fam_leak = _dummy_record("c_fam", "CHEM_B", "ChemB", "FAM_TEST")

    reg = ConditionGeneResponseRegistry(records=(r_train, r_mix_leak, r_fam_leak), registry_id="audit_reg")
    filtered = filter_registry_by_training_partition(
        registry=reg,
        training_chemical_ids={"CHEM_A", "CHEM_B"},
        training_study_family_ids={"FAM_TRAIN"},
        held_out_chemical_ids={"CHEM_TEST"},
        held_out_study_family_ids={"FAM_TEST"},
    )
    assert [r.contrast_id for r in filtered.records] == ["c_train"]

    leaked_edge = GeneNetworkEdge(
        edge_id=derive_edge_id("ENSG1", "ENSG2", "DATA_ADAPTIVE_PREDICTION_FEATURE", "Stage8B"),
        gene_a_canonical_id="ENSG1",
        gene_b_canonical_id="ENSG2",
        relationship_type=NetworkRelationshipType.DATA_ADAPTIVE_PREDICTION_FEATURE,
        interaction_nature=InteractionNature.STATISTICAL_CO_RESPONSE,
        evidence_source="Stage8B",
        evidence_version="1.0.0",
        evidence_category=EvidenceCategory.EMPIRICAL_CORESPONSE,
        statistical_metric_name="spearman_rho",
        statistical_estimate=0.8,
        p_value=0.001,
        adjusted_p_value=0.01,
        compound_context=("CHEM_TEST",),
        study_context=("FAM_TEST",),
    )
    net = BiologicalNetwork(
        network_id="net_leak_test",
        network_name="Leakage Audit Network",
        relationship_type=NetworkRelationshipType.DATA_ADAPTIVE_PREDICTION_FEATURE,
        edges=(leaked_edge,),
        source_database="Stage8B",
    )
    ok, violations = verify_partition_isolation(
        net,
        held_out_chemicals={"CHEM_TEST"},
        held_out_study_families={"FAM_TEST"},
    )
    assert ok is False
    assert len(violations) >= 2


def test_stage11_and_12_label_leakage_guard_rejects_outcome_columns() -> None:
    with pytest.raises(ValueError, match="DNT label leakage"):
        assert_no_label_leakage(["ENSG000001", "dnt_label"], context="stage11_features")
    for col in ("dnt_classification", "oecd_377_reference_class", "single_chemical_training_eligible"):
        assert col in FORBIDDEN_LEAKAGE_COLUMNS


def test_stage11_12_placeholder_dirs_await_team_approval() -> None:
    for rel in ("src/labels", "src/models", "src/validation"):
        py_files = list((REPO_ROOT / rel).glob("*.py"))
        assert py_files == [], f"Unexpected unapproved Stage 9-12 code in {rel}: {py_files}"
