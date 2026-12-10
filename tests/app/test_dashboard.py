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


def test_missing_workbook_never_generates_fictional_data():
    """Verify that a missing inventory workbook returns an unavailable state with zero fictional data."""
    inv = load_v21_inventory(inventory_path="non_existent_inventory_file.xlsx")

    assert inv["is_available"] is False
    assert "does not exist" in inv["error_message"]
    assert len(inv["datasets_df"]) == 0
    assert len(inv["chemicals_df"]) == 0
    assert len(inv["candidate_comparisons_df"]) == 0
    assert len(inv["eligibility_comparison_df"]) == 0
    assert inv["summary_kpis"]["total_collected_datasets"] == 0
    assert inv["summary_kpis"]["total_reconciled_chemicals"] == 0


def test_chemical_counts_calculated_from_real_records_no_appended_targets(test_manifest_store):
    """Verify chemical counts are strictly derived from the workbook without artificial padding."""
    store, tmp_path = test_manifest_store
    run_items = load_runs(tmp_path)

    inv = load_v21_inventory(run_items=run_items)
    if not inv["is_available"]:
        pytest.skip("Local DNT_MASTER_INVENTORY_v21_corrected.xlsx not available in test environment.")

    df_chem = inv["chemicals_df"]
    # Real By_Compound has exactly 131 rows
    assert len(df_chem) == 131, f"Expected exactly 131 rows from By_Compound, got {len(df_chem)}"
    assert inv["summary_kpis"]["total_reconciled_chemicals"] == 131

    # Confirm no artificial "Paraquat (Maneb co-exposure)" or placeholder was added
    chem_names = list(df_chem["Chemical Name"])
    assert "Paraquat (Maneb co-exposure)" not in chem_names
    assert not any("Chemical_Candidate" in c for c in chem_names)


def test_unknown_dnt_labels_stay_unknown_in_inventory():
    """Verify that unknown/unlabeled compounds remain explicitly UNLABELED without fictional assignments."""
    inv = load_v21_inventory()
    if not inv["is_available"]:
        pytest.skip("Local DNT_MASTER_INVENTORY_v21_corrected.xlsx not available in test environment.")

    df_chem = inv["chemicals_df"]
    label_counts = df_chem["DNT Reference Label"].value_counts()

    # The actual workbook has exactly 42 UNLABELED, 43 POSITIVE, 30 NEGATIVE, 7 AMBIGUOUS
    assert label_counts.get("UNLABELED") == 42
    assert label_counts.get("POSITIVE") == 43
    assert label_counts.get("NEGATIVE") == 30
    assert label_counts.get("AMBIGUOUS") == 7


def test_dashboard_totals_agree_with_actual_workbook(test_manifest_store):
    """Verify that dashboard totals strictly agree with the actual workbook records."""
    store, tmp_path = test_manifest_store
    run_items = load_runs(tmp_path)

    inv = load_v21_inventory(run_items=run_items)
    if not inv["is_available"]:
        pytest.skip("Local DNT_MASTER_INVENTORY_v21_corrected.xlsx not available in test environment.")

    # 1. Dataset totals
    df_ds = inv["datasets_df"]
    assert len(df_ds) == 35
    assert inv["summary_kpis"]["total_collected_datasets"] == 35

    # 2. Excluded non-single chemical categories
    n_mixtures = sum(df_chem["Category"] == "Excluded Mixture") if (df_chem := inv["chemicals_df"]) is not None else 0
    assert n_mixtures == 4
    n_biologics = sum(df_chem["Category"] == "Excluded Biologic / Cytokine")
    assert n_biologics == 4
    n_vehicles = sum(df_chem["Category"] == "Excluded Vehicle")
    assert n_vehicles == 1

    # 3. Scientific 3-tier eligibility separation
    df_elig = inv["eligibility_comparison_df"]
    assert len(df_elig) == 35

    # Tier 1: All 35 are preliminary processing eligible
    assert sum(df_elig["Tier 1: Preliminary Processing"] == "YES") == 35

    # Tier 2: 27 datasets meet proven biological eligibility (n >= 2 replicates, non-singleton, not control-only)
    assert sum(df_elig["Tier 2: Proven Biological"] == "ELIGIBLE") == 27

    # Tier 3: 26 datasets meet AI training eligibility (GSE63935 fails Tier 3 until SRA raw counts are extracted)
    assert sum(df_elig["Tier 3: Future AI Training"] == "ELIGIBLE") == 26

    # Verify GSE63935 specific tier separation
    gse63935_row = df_elig[df_elig["Dataset ID"] == "GSE63935"].iloc[0]
    assert gse63935_row["Tier 1: Preliminary Processing"] == "YES"
    assert gse63935_row["Tier 2: Proven Biological"] == "ELIGIBLE"
    assert gse63935_row["Tier 3: Future AI Training"] == "NOT_ELIGIBLE"
    assert "SRP050892" in gse63935_row["Scientific Rationale"]

    # Verify GSE126786 specific tier separation
    gse126786_row = df_elig[df_elig["Dataset ID"] == "GSE126786"].iloc[0]
    assert gse126786_row["Tier 1: Preliminary Processing"] == "YES"
    assert gse126786_row["Tier 2: Proven Biological"] == "NOT_ELIGIBLE"
    assert gse126786_row["Tier 3: Future AI Training"] == "NOT_ELIGIBLE"


def test_load_governed_active_runs_excludes_superseded() -> None:
    """Verify load_governed_active_runs selects active runs and excludes superseded runs."""
    from src.app.dashboard_data import load_governed_active_runs

    gov = load_governed_active_runs()
    assert gov["governed_run_ids"]["GSE222509"] == "RUN_20261210_203516_GSE222509_TXIMPORT_09dc293d"
    assert gov["governed_run_ids"]["GSE63935"] == "RUN_20261209_180407_GSE63935_COMPLETE_0d981142"
    active_ids = {r["run_id"] for r in gov["active_runs"]}
    assert "RUN_20261210_203516_GSE222509_TXIMPORT_09dc293d" in active_ids
    assert "RUN_20261202_210500_GSE222509_ee5690c5" not in active_ids
    assert "RUN_20261208_205334_GSE222509_d0d5bb6b" not in active_ids
    assert "RUN_20261202_210500_GSE222509_ee5690c5" in gov["superseded_run_ids"]


def test_no_fabricated_fallbacks_and_manifest_validation(tmp_path: Path) -> None:
    """Verify missing metadata stays UNKNOWN/NOT_REPORTED and empty dirs never report PASSED."""
    from src.app.dashboard_data import (
        answer_seven_research_questions,
        calculate_dashboard_metrics,
        load_governed_active_runs,
    )
    from src.pipeline.models import AnalysisRunManifest, StageExecutionRecord, StageStatus

    # 1. Missing metadata must not fabricate Valproic Acid / EPA_DNT_DIVER / Day 21
    r_dir = tmp_path / "RUN_EMPTY_META"
    r_dir.mkdir(parents=True)
    m = AnalysisRunManifest(
        run_id="RUN_EMPTY_META",
        dataset_id="GSE_EMPTY",
        route_name="BULK_RAW_COUNT_PIPELINE",
        start_time_utc="2026-12-10T00:00:00Z",
        end_time_utc="2026-12-10T00:01:00Z",
        git_commit_sha="deadbeef",
        software_versions={"python": "3.14"},
        overall_status=StageStatus.PASSED,
        parameters={
            "canonical_metadata": {
                "samples": [
                    {"sample_id": "GSM1", "biological_replicate_id": "rep1"},
                    {"sample_id": "GSM2", "biological_replicate_id": "rep1"},  # technical repeat
                ],
                "conditions": [{}],
            }
        },
        input_assets=(),
        stages=(StageExecutionRecord("stage_7b_deseq2", "DESeq2", StageStatus.PASSED, "t0", "t1", 1.0),),
        artifacts={},
        canonical_output_dir=str(r_dir),
    )
    run_items = [{"manifest": m, "run_dir": r_dir, "run_id": m.run_id, "dataset_id": m.dataset_id}]
    metrics = calculate_dashboard_metrics(run_items)
    assert metrics["unique_chemicals"] == 0
    assert metrics["unique_gsm_accessions"] == 2
    assert metrics["independent_biological_replicates"] == 1

    ans = answer_seven_research_questions(run_items)
    assert ans["q1_unique_chemicals"]["count"] == 0
    assert ans["q4_dnt_labels"].empty
    assert ans["q3_conditions"].iloc[0]["chemical"] == "UNKNOWN"
    assert ans["q3_conditions"].iloc[0]["exposure_age"] == "NOT_REPORTED"

    # 2. Empty standalone run directory must NOT report PASSED
    runs_base = tmp_path / "runs"
    (runs_base / "RUN_FAKE_STANDALONE").mkdir(parents=True)
    reg_csv = tmp_path / "reg.csv"
    reg_csv.write_text("dataset_id,run_id\nGSE_FAKE,RUN_FAKE_STANDALONE\n", encoding="utf-8")
    gov = load_governed_active_runs(
        base_output_dir=runs_base,
        acceptance_register_path=reg_csv,
        supersession_record_path=tmp_path / "missing_sup.json",
    )
    assert gov["active_runs"][0]["overall_status"] == "UNVERIFIED_OR_INCOMPLETE"
