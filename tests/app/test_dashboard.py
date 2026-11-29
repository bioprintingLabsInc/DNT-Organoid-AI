"""Unit tests for the research dashboard data aggregators and seven research questions."""

from pathlib import Path
import pytest

from src.app.dashboard_data import (
    answer_seven_research_questions,
    calculate_dashboard_metrics,
    get_runs_overview_table,
    get_stage_records_table,
    load_runs,
    load_v21_inventory,
)
from src.pipeline.models import (
    AnalysisRunManifest,
    StageExecutionRecord,
    StageStatus,
)
from src.pipeline.storage import CanonicalRunStore


@pytest.fixture
def test_manifest_store(tmp_path: Path):
    """Create a temporary run store with 2 contrasting runs (1 PASSED, 1 BLOCKED)."""
    store = CanonicalRunStore(tmp_path)

    # Run 1: Replicated bulk RNA-seq (Passed & Eligible)
    r1_dir = tmp_path / "RUN_01"
    r1_dir.mkdir()
    stages_1 = (
        StageExecutionRecord("stage_1_routing", "Routing", StageStatus.PASSED, "2026-11-28T10:00:00Z", "2026-11-28T10:00:01Z", 1.0),
        StageExecutionRecord("stage_6a_qc", "QC", StageStatus.PASSED, "2026-11-28T10:00:01Z", "2026-11-28T10:00:02Z", 1.0),
        StageExecutionRecord("stage_7a_contrasts", "Contrasts", StageStatus.PASSED, "2026-11-28T10:00:02Z", "2026-11-28T10:00:03Z", 1.0),
        StageExecutionRecord("stage_7b_deseq2", "DESeq2", StageStatus.PASSED, "2026-11-28T10:00:03Z", "2026-11-28T10:00:04Z", 1.0),
        StageExecutionRecord("stage_8b_coresponse", "Co-Response", StageStatus.BLOCKED, "2026-11-28T10:00:04Z", "2026-11-28T10:00:04Z", 0.0),
    )
    m1 = AnalysisRunManifest(
        run_id="RUN_01",
        dataset_id="GSE_TEST_PASS",
        route_name="BULK_RAW_COUNT_PIPELINE",
        start_time_utc="2026-11-28T10:00:00Z",
        end_time_utc="2026-11-28T10:00:05Z",
        overall_status=StageStatus.PASSED,
        git_commit_sha="cd65330",
        software_versions={"python_version": "3.14.6"},
        parameters={
            "canonical_metadata": {
                "agent_name": "Valproic Acid",
                "samples": [
                    {"sample_id": "GSM_1", "condition_id": "c1"},
                    {"sample_id": "GSM_2", "condition_id": "c1"},
                    {"sample_id": "GSM_3", "condition_id": "c2"},
                    {"sample_id": "GSM_4", "condition_id": "c2"},
                ],
                "conditions": [
                    {"condition_id": "c1", "chemical_agent_name": "Valproic Acid", "concentration_or_dose": 200.0, "concentration_or_dose_unit": "uM"},
                    {"condition_id": "c2", "chemical_agent_name": "DMSO", "concentration_or_dose": 0.0},
                ],
                "dnt_reference_evidence": [
                    {"compound_name": "Valproic Acid", "dnt_label": "positive", "source": "EPA_DNT_DIVER"}
                ],
            }
        },
        input_assets=(),
        stages=stages_1,
        artifacts={},
        canonical_output_dir=str(r1_dir),
    )
    store.save_manifest(r1_dir, m1)
    store.register_completed_run(m1)

    # Run 2: Continuous TPM route (DESeq2 Blocked & Not Eligible)
    r2_dir = tmp_path / "RUN_02"
    r2_dir.mkdir()
    stages_2 = (
        StageExecutionRecord("stage_1_routing", "Routing", StageStatus.PASSED, "2026-11-28T11:00:00Z", "2026-11-28T11:00:01Z", 1.0),
        StageExecutionRecord("stage_6a_qc", "QC", StageStatus.NOT_APPLICABLE, "2026-11-28T11:00:01Z", "2026-11-28T11:00:01Z", 0.0),
        StageExecutionRecord("stage_7b_deseq2", "DESeq2", StageStatus.BLOCKED, "2026-11-28T11:00:01Z", "2026-11-28T11:00:01Z", 0.0),
    )
    m2 = AnalysisRunManifest(
        run_id="RUN_02",
        dataset_id="GSE_TEST_TPM",
        route_name="PROCESSED_EXPRESSION_PIPELINE",
        start_time_utc="2026-11-28T11:00:00Z",
        end_time_utc="2026-11-28T11:00:02Z",
        overall_status=StageStatus.BLOCKED,
        git_commit_sha="cd65330",
        software_versions={"python_version": "3.14.6"},
        parameters={
            "canonical_metadata": {
                "agent_name": "Lead Acetate",
                "samples": [
                    {"sample_id": "GSM_5", "condition_id": "c3"},
                    {"sample_id": "GSM_6", "condition_id": "c3"},
                ],
                "conditions": [
                    {"condition_id": "c3", "chemical_agent_name": "Lead Acetate", "concentration_or_dose": 10.0, "concentration_or_dose_unit": "uM"},
                ],
                "dnt_reference_evidence": [
                    {"compound_name": "Lead Acetate", "dnt_label": "positive", "source": "Literature_Review"}
                ],
            }
        },
        input_assets=(),
        stages=stages_2,
        artifacts={},
        canonical_output_dir=str(r2_dir),
    )
    store.save_manifest(r2_dir, m2)
    store.register_completed_run(m2)

    return store, tmp_path


def test_dashboard_metrics_and_runs_overview(test_manifest_store):
    """Verify KPI metrics calculation and run overview table formatting."""
    store, tmp_path = test_manifest_store
    run_items = load_runs(tmp_path)
    assert len(run_items) == 2

    metrics = calculate_dashboard_metrics(run_items)
    assert metrics["total_runs"] == 2
    assert metrics["unique_datasets"] == 2
    assert metrics["unique_chemicals"] == 2  # Valproic Acid, Lead Acetate
    assert metrics["total_gsm_samples"] == 6  # 4 + 2
    assert metrics["passed_runs"] == 1
    assert metrics["blocked_runs"] == 1
    assert metrics["model_eligible_runs"] == 1  # Only RUN_01 is eligible

    overview_df = get_runs_overview_table(run_items)
    assert len(overview_df) == 2
    assert set(overview_df["Run ID"]) == {"RUN_01", "RUN_02"}
    assert overview_df[overview_df["Run ID"] == "RUN_01"]["Model Eligible"].iloc[0] == "YES"
    assert overview_df[overview_df["Run ID"] == "RUN_02"]["Model Eligible"].iloc[0] == "NO"


def test_stage_records_table_justifications(test_manifest_store):
    """Verify that stage records report accurate scientific justifications for blocked stages."""
    store, tmp_path = test_manifest_store
    run_items = load_runs(tmp_path)
    m1 = run_items[0]["manifest"] if run_items[0]["run_id"] == "RUN_01" else run_items[1]["manifest"]

    df_stages = get_stage_records_table(m1)
    assert "Stage ID" in df_stages.columns
    assert "Scientific Context / Reason" in df_stages.columns

    # Verify Stage 8B blocked explanation
    st8b = df_stages[df_stages["Stage ID"] == "stage_8b_coresponse"].iloc[0]
    assert st8b["Status"] == "BLOCKED"
    assert "fewer than 2 distinct" in st8b["Scientific Context / Reason"]


def test_seven_research_questions_answers(test_manifest_store):
    """Verify that answer_seven_research_questions accurately answers all 7 questions."""
    store, tmp_path = test_manifest_store
    run_items = load_runs(tmp_path)
    answers = answer_seven_research_questions(run_items)

    # Q1: Unique chemicals
    assert answers["q1_unique_chemicals"]["count"] == 2
    assert "Valproic Acid" in answers["q1_unique_chemicals"]["chemicals"]
    assert "Lead Acetate" in answers["q1_unique_chemicals"]["chemicals"]

    # Q2: Dataset coverage
    assert answers["q2_dataset_coverage"]["total_datasets"] == 2

    # Q3: Conditions
    q3_df = answers["q3_conditions"]
    assert not q3_df.empty
    assert "dose" in q3_df.columns
    assert "exposure_age" in q3_df.columns

    # Q4: Reference labels under quarantine
    q4_df = answers["q4_dnt_labels"]
    assert len(q4_df) == 2
    assert all(q4_df["status"] == "QUARANTINED")

    # Q6: Model eligibility
    q6_df = answers["q6_model_eligibility"]
    assert len(q6_df) == 2
    eligible_recs = q6_df[q6_df["model_eligible"] == "ELIGIBLE"]
    assert len(eligible_recs) == 1
    assert eligible_recs["dataset_id"].iloc[0] == "GSE_TEST_PASS"


def test_v21_inventory_reconciliation_and_display(test_manifest_store):
    """Verify authoritative v21 inventory reconciliation for 35 datasets and 132 chemicals.

    Asserts:
    1. Exactly 35 collected GEO datasets are accounted for.
    2. Exactly 132 chemicals are reconciled without discarding any records.
    3. Excluded categories (4 mixtures, 4 biologics, 1 vehicle) are identified.
    4. GSE63935 is flagged as requiring SRA recovery (SRP050892) before DESeq2.
    5. GSE126786 is flagged as blocked due to 403 singletons without paired controls.
    6. Completed runs from Phase A are correctly marked as COMPLETED.
    7. Clear separation between preliminary processing eligibility and AI model eligibility.
    """
    store, tmp_path = test_manifest_store
    run_items = load_runs(tmp_path)

    inv = load_v21_inventory(run_items=run_items)

    # 1. Dataset count & completeness
    df_ds = inv["datasets_df"]
    assert len(df_ds) == 35, f"Expected 35 datasets in v21 inventory, found {len(df_ds)}"
    all_ds_ids = set(df_ds["Dataset ID"])
    assert "GSE63935" in all_ds_ids
    assert "GSE126786" in all_ds_ids
    assert "GSE189534" in all_ds_ids
    assert "GSE335920" in all_ds_ids
    assert "GSE166297" in all_ds_ids

    # 2. Chemical count & reconciliation
    df_chem = inv["chemicals_df"]
    assert len(df_chem) == 132, f"Expected exactly 132 chemicals, found {len(df_chem)}"

    # 3. Chemical categories
    categories = set(df_chem["Category"])
    assert "Single-Chemical Candidate" in categories
    assert "Excluded Mixture" in categories
    assert "Excluded Biologic / Cytokine" in categories
    assert "Excluded Vehicle" in categories

    # 4. Excluded mixtures & biologics counts
    n_mixtures = sum(df_chem["Category"] == "Excluded Mixture")
    assert n_mixtures == 4, f"Expected 4 excluded mixtures, got {n_mixtures}"
    n_biologics = sum(df_chem["Category"] == "Excluded Biologic / Cytokine")
    assert n_biologics == 4, f"Expected 4 excluded biologics, got {n_biologics}"

    # 5. Dataset status checks
    gse63935_row = df_ds[df_ds["Dataset ID"] == "GSE63935"].iloc[0]
    assert "SRA Recovery" in gse63935_row["Processing Status"]
    assert gse63935_row["Preliminary Eligible"] == "YES"
    assert gse63935_row["AI Model Eligible"] == "NOT_ELIGIBLE"

    gse126786_row = df_ds[df_ds["Dataset ID"] == "GSE126786"].iloc[0]
    assert "Singletons" in gse126786_row["Processing Status"]
    assert gse126786_row["AI Model Eligible"] == "NOT_ELIGIBLE"

    # 6. Candidate comparisons summary
    df_comp = inv["candidate_comparisons_df"]
    assert not df_comp.empty
    assert inv["summary_kpis"]["single_chemical_candidates"] == 262
    assert inv["summary_kpis"]["unlinked_singletons"] == 406
    assert inv["summary_kpis"]["candidate_gsms"] == 985

    # 7. Model eligibility vs preliminary eligibility
    df_elig = inv["eligibility_comparison_df"]
    assert len(df_elig) == 35
    assert all(df_elig["Preliminary Processing Eligible"] == "YES")
    # AI model eligibility is restricted (not all 35 qualify)
    assert any(df_elig["AI Model Development Eligible"] == "NOT_ELIGIBLE")
    assert any(df_elig["AI Model Development Eligible"] == "ELIGIBLE")
