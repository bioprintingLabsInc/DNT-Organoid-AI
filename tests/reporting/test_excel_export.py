"""Unit and integration tests for the 7-sheet DNT Master Processed Dataset Excel Workbook."""

from io import BytesIO
from pathlib import Path
import openpyxl
import pandas as pd
import pytest

from src.pipeline.models import (
    AnalysisRunConfig,
    AnalysisRunManifest,
    StageExecutionRecord,
    StageStatus,
    UnifiedPipelineResult,
)
from src.pipeline.orchestrator import run_governed_pipeline
from src.pipeline.storage import CanonicalRunStore
from src.reporting.excel_export import (
    build_master_workbook_data,
    export_dnt_master_workbook,
    export_dnt_master_workbook_bytes,
    write_dnt_master_workbook,
)


@pytest.fixture
def mock_run_result(tmp_path: Path) -> UnifiedPipelineResult:
    """Construct a realistic mock UnifiedPipelineResult with all stages and artifacts."""
    run_dir = tmp_path / "RUN_20261128_TEST_01"
    run_dir.mkdir(parents=True)

    # Save mock artifacts
    deseq2_csv = run_dir / "deseq2_results.csv"
    pd.DataFrame([
        {
            "contrast_id": "rel_vpa_d28_vs_ctrl",
            "dataset_id": "GSE_SYNTH_001",
            "canonical_gene_id": "ENSG00000141510",
            "approved_symbol": "TP53",
            "base_mean": 1250.4,
            "log2_fold_change": 1.45,
            "lfc_standard_error": 0.22,
            "wald_statistic": 6.59,
            "p_value": 4.3e-11,
            "adjusted_p_value_bh": 1.2e-9,
            "treatment_gsm_ids": "GSM_TRT_1;GSM_TRT_2",
            "control_gsm_ids": "GSM_CTRL_1;GSM_CTRL_2",
        },
        {
            "contrast_id": "rel_vpa_d28_vs_ctrl",
            "dataset_id": "GSE_SYNTH_001",
            "canonical_gene_id": "ENSG00000012048",
            "approved_symbol": "BRCA1",
            "base_mean": 840.1,
            "log2_fold_change": -0.85,
            "lfc_standard_error": 0.18,
            "wald_statistic": -4.72,
            "p_value": 2.3e-6,
            "adjusted_p_value_bh": 1.5e-5,
            "treatment_gsm_ids": "GSM_TRT_1;GSM_TRT_2",
            "control_gsm_ids": "GSM_CTRL_1;GSM_CTRL_2",
        },
    ]).to_csv(deseq2_csv, index=False)

    ex_csv = run_dir / "excluded_genes_audit.csv"
    pd.DataFrame([
        {
            "gene_id": "ENSG00000999999",
            "exclusion_reason": "ALL_ZERO_ROW",
            "details": "Zero counts across all 4 samples",
        }
    ]).to_csv(ex_csv, index=False)

    ev_csv = run_dir / "chemical_gene_pathway_evidence.csv"
    pd.DataFrame([
        {
            "evidence_id": "ev_001",
            "chemical_name": "Valproic Acid",
            "gene_symbol": "TP53",
            "pathway_name": "nervous system development",
            "log2_fold_change": 1.45,
            "adjusted_p_value": 1.2e-9,
        }
    ]).to_csv(ev_csv, index=False)

    # Stages
    stages = (
        StageExecutionRecord("stage_1_routing", "Routing", StageStatus.PASSED, "2026-11-28T12:00:00Z", "2026-11-28T12:00:01Z", 1.0),
        StageExecutionRecord("stage_3_metadata", "Metadata", StageStatus.PASSED, "2026-11-28T12:00:01Z", "2026-11-28T12:00:02Z", 1.0),
        StageExecutionRecord("stage_5_ingestion", "Ingestion", StageStatus.PASSED, "2026-11-28T12:00:02Z", "2026-11-28T12:00:03Z", 1.0),
        StageExecutionRecord("stage_6a_qc", "QC", StageStatus.PASSED, "2026-11-28T12:00:03Z", "2026-11-28T12:00:04Z", 1.0),
        StageExecutionRecord("stage_6b_harmonization", "Harmonization", StageStatus.PASSED, "2026-11-28T12:00:04Z", "2026-11-28T12:00:05Z", 1.0),
        StageExecutionRecord("stage_6c_normalization", "Normalization", StageStatus.PASSED, "2026-11-28T12:00:05Z", "2026-11-28T12:00:06Z", 1.0),
        StageExecutionRecord("stage_7a_contrasts", "Contrasts", StageStatus.PASSED, "2026-11-28T12:00:06Z", "2026-11-28T12:00:07Z", 1.0),
        StageExecutionRecord("stage_7b_deseq2", "DESeq2", StageStatus.PASSED, "2026-11-28T12:00:07Z", "2026-11-28T12:00:08Z", 1.0),
        StageExecutionRecord("stage_8a_cross_study", "Cross-Study", StageStatus.PASSED, "2026-11-28T12:00:08Z", "2026-11-28T12:00:09Z", 1.0),
        StageExecutionRecord("stage_8b_coresponse", "Co-Response", StageStatus.BLOCKED, "2026-11-28T12:00:09Z", "2026-11-28T12:00:09Z", 0.0),
        StageExecutionRecord("stage_8c_pathway", "Pathways", StageStatus.PASSED, "2026-11-28T12:00:09Z", "2026-11-28T12:00:10Z", 1.0),
        StageExecutionRecord("stage_8d_evidence", "Evidence", StageStatus.PASSED, "2026-11-28T12:00:10Z", "2026-11-28T12:00:11Z", 1.0),
    )

    manifest = AnalysisRunManifest(
        run_id="RUN_20261128_TEST_01",
        dataset_id="GSE_SYNTH_001",
        route_name="BULK_RAW_COUNT_PIPELINE",
        start_time_utc="2026-11-28T12:00:00Z",
        end_time_utc="2026-11-28T12:00:11Z",
        overall_status=StageStatus.PASSED,
        git_commit_sha="cd653309d58b2525ef8020d4c7e9e87c26f0ce96",
        software_versions={"python_version": "3.14.6", "deseq2_version": "1.46.0"},
        parameters={
            "canonical_metadata": {
                "studies": [{"study_id": "GSE_SYNTH_001", "study_title": "Synthetic Human Cortical Organoid VPA Exposure Study"}],
                "samples": [
                    {"sample_id": "GSM_CTRL_1", "condition_id": "cond_ctrl", "condition_type": "control", "organoid": "cerebral organoid", "region": "cortex", "dose": 0.0, "duration": 24.0, "cell_line": "H9"},
                    {"sample_id": "GSM_CTRL_2", "condition_id": "cond_ctrl", "condition_type": "control", "organoid": "cerebral organoid", "region": "cortex", "dose": 0.0, "duration": 24.0, "cell_line": "H9"},
                    {"sample_id": "GSM_TRT_1", "condition_id": "cond_trt", "condition_type": "treatment", "organoid": "cerebral organoid", "region": "cortex", "dose": 200.0, "duration": 24.0, "cell_line": "H9"},
                    {"sample_id": "GSM_TRT_2", "condition_id": "cond_trt", "condition_type": "treatment", "organoid": "cerebral organoid", "region": "cortex", "dose": 200.0, "duration": 24.0, "cell_line": "H9"},
                ],
                "conditions": [
                    {"condition_id": "cond_ctrl", "chemical_agent_name": "DMSO", "concentration_or_dose": 0.0},
                    {"condition_id": "cond_trt", "chemical_agent_name": "Valproic Acid", "chemical_agent_id": "CHEBI:39867", "concentration_or_dose": 200.0, "concentration_or_dose_unit": "uM", "exposure_duration": 24.0, "exposure_duration_unit": "hours"},
                ],
                "treatment_control_relationships": [
                    {
                        "relationship_id": "rel_vpa_d28_vs_ctrl",
                        "treatment_condition_ids": ["cond_trt"],
                        "matched_control_condition_ids": ["cond_ctrl"],
                    }
                ],
                "dnt_reference_evidence": [
                    {
                        "compound_name": "Valproic Acid",
                        "chemical_agent_id": "CHEBI:39867",
                        "dnt_label": "positive",
                        "source": "EPA_DNT_DIVER",
                        "confidence": "high",
                    }
                ],
            }
        },
        input_assets=({"path": "counts.tsv", "sha256": "abc123"},),
        stages=stages,
        artifacts={"deseq2_results.csv": "hash123", "excluded_genes_audit.csv": "hash456"},
        canonical_output_dir=str(run_dir),
    )

    store = CanonicalRunStore(tmp_path)
    store.save_manifest(run_dir, manifest)
    store.register_completed_run(manifest)

    return UnifiedPipelineResult(
        run_id="RUN_20261128_TEST_01",
        dataset_id="GSE_SYNTH_001",
        manifest=manifest,
        canonical_output_dir=run_dir,
        stage_records={s.stage_id: s for s in stages},
        artifacts={"deseq2_results.csv": deseq2_csv, "excluded_genes_audit.csv": ex_csv},
    )


def test_master_workbook_data_extraction(mock_run_result: UnifiedPipelineResult):
    """Verify that build_master_workbook_data extracts all seven canonical sheets."""
    dfs = build_master_workbook_data(runs=[mock_run_result])

    expected_sheets = [
        "Dataset Overview",
        "GSM Metadata",
        "Treatment–Control Comparisons",
        "Analysis Results",
        "Chemical Summary",
        "DNT Reference Labels",
        "Processing History",
    ]
    assert list(dfs.keys()) == expected_sheets

    # Sheet 1: Dataset Overview
    ds_df = dfs["Dataset Overview"]
    assert len(ds_df) == 1
    assert ds_df["dataset_id"].iloc[0] == "GSE_SYNTH_001"
    assert ds_df["model_development_eligible"].iloc[0] == "YES"
    assert ds_df["total_gsm_samples"].iloc[0] == 4

    # Sheet 2: GSM Metadata
    gsm_df = dfs["GSM Metadata"]
    assert len(gsm_df) == 4
    assert set(gsm_df["gsm_accession"]) == {"GSM_CTRL_1", "GSM_CTRL_2", "GSM_TRT_1", "GSM_TRT_2"}
    assert "exposure_start_time_or_stage" in gsm_df.columns
    assert "treatment_collection_age_or_stage" in gsm_df.columns

    # Sheet 3: Treatment-Control Comparisons
    rel_df = dfs["Treatment–Control Comparisons"]
    assert len(rel_df) == 1
    assert rel_df["chemical_agent_name"].iloc[0] == "Valproic Acid"
    assert bool(rel_df["biological_replication_verified"].iloc[0]) is True
    assert rel_df["contrast_status"].iloc[0] == "ELIGIBLE"
    assert "GSM_TRT_1" in rel_df["treatment_gsm_ids"].iloc[0]
    assert "GSM_CTRL_1" in rel_df["control_gsm_ids"].iloc[0]

    # Sheet 4: Analysis Results
    ar_df = dfs["Analysis Results"]
    assert len(ar_df) == 3  # 2 evaluated DEGs + 1 excluded
    de_eval = ar_df[ar_df["result_status"] == "EVALUATED"]
    assert len(de_eval) == 2
    assert "TP53" in de_eval["approved_symbol"].values
    assert "BRCA1" in de_eval["approved_symbol"].values
    de_excl = ar_df[ar_df["result_status"] == "EXCLUDED"]
    assert len(de_excl) == 1
    assert de_excl["exclusion_reason"].iloc[0] == "ALL_ZERO_ROW"

    # Sheet 5: Chemical Summary
    chem_df = dfs["Chemical Summary"]
    assert len(chem_df) >= 1
    vpa_row = chem_df[chem_df["chemical_agent_name"] == "Valproic Acid"].iloc[0]
    assert vpa_row["significant_degs_fdr05"] == 2
    assert vpa_row["model_eligible_contrasts_count"] == 1

    # Sheet 6: DNT Reference Labels
    lbl_df = dfs["DNT Reference Labels"]
    assert len(lbl_df) == 1
    assert lbl_df["chemical_agent_name"].iloc[0] == "Valproic Acid"
    assert lbl_df["reference_label"].iloc[0] == "positive"
    assert lbl_df["quarantine_status"].iloc[0] == "QUARANTINED_FROM_FEATURES"

    # Sheet 7: Processing History
    hist_df = dfs["Processing History"]
    assert len(hist_df) == 1
    assert hist_df["run_id"].iloc[0] == "RUN_20261128_TEST_01"
    assert hist_df["overall_status"].iloc[0] == "PASSED"
    assert hist_df["stage_8b_coresponse"].iloc[0] == "BLOCKED"


def test_excel_file_and_bytes_generation(mock_run_result: UnifiedPipelineResult, tmp_path: Path):
    """Verify that export_dnt_master_workbook generates a valid Excel workbook with styling."""
    out_xlsx = tmp_path / "DNT_Master_Processed_Dataset.xlsx"
    res_path = export_dnt_master_workbook(runs=[mock_run_result], output_path=out_xlsx)
    assert res_path.exists()
    assert res_path.stat().st_size > 5000

    # Load workbook and verify sheets and freeze panes
    wb = openpyxl.load_workbook(res_path)
    expected_sheets = [
        "Dataset Overview",
        "GSM Metadata",
        "Treatment–Control Comparisons",
        "Analysis Results",
        "Chemical Summary",
        "DNT Reference Labels",
        "Processing History",
    ]
    assert wb.sheetnames == expected_sheets

    for s_name in expected_sheets:
        ws = wb[s_name]
        assert ws.freeze_panes == "A2"
        # Check header font and color
        h_cell = ws.cell(row=1, column=1)
        assert h_cell.font.bold is True
        assert h_cell.fill.start_color.rgb == "001E3A8A"

    # Test bytes export
    b_data = export_dnt_master_workbook_bytes(runs=[mock_run_result])
    assert isinstance(b_data, bytes)
    assert len(b_data) > 5000
    wb_from_bytes = openpyxl.load_workbook(BytesIO(b_data))
    assert wb_from_bytes.sheetnames == expected_sheets


def test_consolidated_review_workbook_reconciliation_and_superseded_exclusion(tmp_path: Path) -> None:
    """Verify consolidated review workbook reconciles all counts and excludes superseded runs."""
    from src.reporting.excel_export import build_consolidated_review_workbook_data, export_consolidated_review_workbook

    inv_p = Path(r"C:\Users\chari\Downloads\challange\dataset\DNT_MASTER_INVENTORY_v21_corrected (1).xlsx")
    if not inv_p.exists():
        pytest.skip("Authoritative V21 inventory workbook not available")

    dfs = build_consolidated_review_workbook_data(inventory_path=inv_p)
    assert list(dfs.keys()) == [
        "Executive Summary",
        "Dataset Overview",
        "Treatment-Control Comparisons",
        "Processed Scientific Results",
        "Chemical & DNT Labels",
        "GSM Metadata",
        "Scientific Validation",
        "Processing History & Superseded",
    ]
    assert len(dfs["Dataset Overview"]) == 52
    assert len(dfs["Treatment-Control Comparisons"]) == 272  # 271 governed + 1 pending GSE210682
    assert len(dfs["Processed Scientific Results"]) == 272
    assert len(dfs["Chemical & DNT Labels"]) == 131
    assert len(dfs["GSM Metadata"]) == 3089  # 2165 usable + 924 not usable
    assert len(dfs["Scientific Validation"]) == 19
    assert dfs["Dataset Overview"]["geo_url"].str.startswith("https://www.ncbi.nlm.nih.gov/geo/").all()
    assert dfs["GSM Metadata"]["gsm_url"].str.startswith("https://www.ncbi.nlm.nih.gov/geo/").head(10).all()

    # Verify GSE222509 points to tximport run and remains CORRECTION_REQUIRED
    gse222_ds = dfs["Dataset Overview"][dfs["Dataset Overview"]["dataset_id"] == "GSE222509"].iloc[0]
    assert gse222_ds["active_governed_run_id"] == "RUN_20261210_203516_GSE222509_TXIMPORT_09dc293d"
    assert "RUN_20261202_210500_GSE222509_ee5690c5" in gse222_ds["superseded_run_ids_excluded"]
    assert gse222_ds["training_eligibility"] == "HOLD_PENDING_REVIEW"

    # Verify superseded runs are marked EXCLUDED_SUPERSEDED in history
    hist = dfs["Processing History & Superseded"]
    sup_row = hist[hist["run_id"] == "RUN_20261202_210500_GSE222509_ee5690c5"].iloc[0]
    assert sup_row["selection_status"] == "EXCLUDED_SUPERSEDED"

    # Verify GSE63935 2 blocked Day 16 comparisons are NEEDS_REVIEW + separated governance & review columns
    comps = dfs["Treatment-Control Comparisons"]
    needs_rev = comps[comps["acceptance_decision"] == "NEEDS_REVIEW"]
    assert len(needs_rev) == 2
    assert set(needs_rev["scientific_acceptance_status"]) == {"NEEDS_REVIEW"}
    assert set(needs_rev["verified_biological_independence"]) == {"CONFOUNDED_NEEDS_REVIEW"}
    assert set(needs_rev["final_training_eligibility"]) == {"EXCLUDED_RESTRICTED_NEEDS_REVIEW"}
    assert {"dr_lee_eligibility_approval", "dr_pranav_eligibility_approval", "eligibility_review_notes"}.issubset(comps.columns)

    # Verify 119 filtered candidate chemical DNT label counts + review columns
    chems = dfs["Chemical & DNT Labels"]
    assert {"dr_lee_label_approval", "dr_pranav_label_approval", "label_review_notes"}.issubset(chems.columns)
    cand119 = chems[chems["in_v21_119_candidates"] == True]
    assert len(cand119) == 119
    assert cand119["dnt_label"].value_counts().to_dict() == {
        "POSITIVE": 43,
        "UNLABELED": 42,
        "NEGATIVE": 29,
        "AMBIGUOUS": 5,
    }
    assert {"dr_lee_metadata_approval", "dr_pranav_metadata_approval", "metadata_review_notes"}.issubset(dfs["GSM Metadata"].columns)

    # Verify export to tmp_path
    out_xlsx = export_consolidated_review_workbook(output_path=tmp_path / "review.xlsx", inventory_path=inv_p)
    assert out_xlsx.exists()
    wb = openpyxl.load_workbook(out_xlsx, read_only=True)
    assert len(wb.sheetnames) == 8
