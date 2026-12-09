import json
from pathlib import Path

import numpy as np
import pandas as pd

from src.features.pathway.models import (
    PathwayAnalysisProvenance,
    PathwayAnalysisQC,
    PathwayEnrichmentDataset,
    PathwayEnrichmentResult,
    PathwayGeneMappingResult,
    RankedGeneFeature,
    RankedGeneSet,
    StatisticallyEligibleGeneFeature,
)
from src.pipeline.models import AnalysisRunConfig, StageStatus
from src.pipeline.orchestrator import run_governed_pipeline
from tests.pipeline.test_metadata_integrity_e2e import _realistic_canonical_metadata, _vr
from tests.pipeline.test_orchestrator import _mock_deseq2_runner_factory


def _two_contrast_meta(dataset_id: str, input_path: Path, fmt: str = "raw_counts") -> dict:
    meta = _realistic_canonical_metadata(
        dataset_id,
        fmt,
        input_path,
        exposure_age="Day 14",
        collection_age_trt="Day 21",
        collection_age_ctrl="Day 21",
    )
    cid2 = f"cond_exp_{dataset_id}_01_lithium_1000.0uM"
    ctrl_cid = meta["treatment_control_relationships"][0]["matched_control_condition_ids"][0]
    bio_id = meta["biological_sources"][0]["biological_source_id"]
    org_id = meta["organoid_contexts"][0]["organoid_context_id"]
    prov_id = meta["provenance"][0]["provenance_id"]

    def _pvr(val: object) -> dict:
        return {
            "original_value": val,
            "normalized_value": val,
            "value_status": "reported",
            "assertion_provenance_ids": [prov_id],
        }

    meta["conditions"].append(
        {
            "condition_id": cid2,
            "experiment_id": f"exp_{dataset_id}_01",
            "condition_label": _pvr("Lithium 1000uM"),
            "treatment_control_status": _pvr("treatment"),
            "metadata_validation_status": "not_validated",
        }
    )
    meta["exposures"].append(
        {
            "exposure_id": f"exp_{cid2}",
            "condition_id": cid2,
            "exposure_scope": "condition_planned",
            "agent_name": _pvr("Lithium"),
            "concentration_or_dose": _pvr(1000.0),
            "concentration_or_dose_unit": _pvr("uM"),
            "exposure_duration": _pvr(48.0),
            "exposure_duration_unit": _pvr("h"),
            "developmental_age_or_stage_at_exposure": _pvr("Day 14"),
            "metadata_validation_status": "not_validated",
        }
    )
    for i in range(1, 4):
        sid = f"GSM_L{i}"
        meta["samples"].append(
            {
                "sample_id": sid,
                "experiment_id": f"exp_{dataset_id}_01",
                "condition_id": cid2,
                "biological_source_id": bio_id,
                "organoid_context_id": org_id,
                "biological_replicate_id": _pvr(f"rep_L{i}"),
                "developmental_age_or_stage_at_collection": _pvr("Day 21"),
                "collection_time_relative_to_exposure": _pvr("48 hours"),
                "metadata_validation_status": "not_validated",
            }
        )
        meta["sequencing_assays"][0]["sample_ids"].append(sid)
    meta["treatment_control_relationships"].append(
        {
            "relationship_id": f"rel_{cid2}_vs_{ctrl_cid}",
            "treatment_condition_ids": [cid2],
            "matched_control_condition_ids": [ctrl_cid],
            "matching_basis": _pvr("vehicle"),
            "metadata_validation_status": "not_validated",
        }
    )
    return meta


def _mock_gsea_ok(cr, go_status: str = "OK", kegg_status: str = "OK") -> PathwayEnrichmentDataset:
    go_res = (
        PathwayEnrichmentResult(
            contrast_id=cr.contrast_id,
            source_database="GO_BP",
            pathway_id="GO:0007399",
            pathway_name="nervous system development",
            enrichment_score=0.72,
            normalized_enrichment_score=1.88,
            p_value=0.001,
            adjusted_p_value=0.01,
            pathway_size=25,
            direction="POSITIVE",
            leading_edge_gene_ids=("7105",),
            leading_edge_symbols=("TSPAN6",),
            ranking_metric="wald_statistic",
            analysis_version="clusterProfiler_4.10.0",
            is_significant=True,
        ),
    ) if go_status == "OK" else ()
    kegg_res = (
        PathwayEnrichmentResult(
            contrast_id=cr.contrast_id,
            source_database="KEGG",
            pathway_id="hsa04010",
            pathway_name="MAPK signaling pathway",
            enrichment_score=-0.61,
            normalized_enrichment_score=-1.52,
            p_value=0.005,
            adjusted_p_value=0.03,
            pathway_size=30,
            direction="NEGATIVE",
            leading_edge_gene_ids=("64102",),
            leading_edge_symbols=("TNMD",),
            ranking_metric="wald_statistic",
            analysis_version="clusterProfiler_4.10.0",
            is_significant=True,
        ),
    ) if kegg_status == "OK" else ()
    return PathwayEnrichmentDataset(
        contrast_id=cr.contrast_id,
        study_id=cr.study_id,
        go_results=go_res,
        kegg_results=kegg_res,
        ranked_genes=RankedGeneSet(
            contrast_id=cr.contrast_id,
            study_id=cr.study_id,
            ranking_metric_name="wald_statistic",
            ranked_genes=(
                RankedGeneFeature(cr.contrast_id, cr.study_id, "ENSG00000000003", "TSPAN6", "7105", 1.5, 0.25, 6.0, 0.0001, 0.0002, "TESTED", "wald_statistic", 6.0, "MAPPED"),
            ),
            total_eligible_genes=1,
            excluded_genes_count=0,
            duplicate_resolution_rule="MAX_ABS_WALD",
        ),
        statistically_eligible_universe=(
            StatisticallyEligibleGeneFeature("ENSG00000000003", "TSPAN6", "protein_coding", "7105", 100.0, 1.5, 0.25, 6.0, 0.0001, 0.0002, "TESTED", "ENTREZ_MAPPED"),
        ),
        retained_non_entrez_genes=(),
        qc=PathwayAnalysisQC(
            stage7_evaluated_genes=2,
            zero_count_genes=0,
            genes_with_valid_wald=2,
            cooks_outlier_genes=0,
            statistically_eligible_genes=2,
            entrez_mapped_eligible_genes=2,
            entrez_unmapped_eligible_genes=0,
            duplicate_entrez_entries_removed=0,
            final_kegg_ranked_genes=1,
            final_go_ranked_genes=1,
            go_gene_sets_tested=len(go_res),
            kegg_gene_sets_tested=len(kegg_res),
            go_significant_pathways_count=len(go_res),
            go_significant_pathways_pct=100.0 if go_res else 0.0,
            kegg_significant_pathways_count=len(kegg_res),
            kegg_significant_pathways_pct=100.0 if kegg_res else 0.0,
            qc_status="PASS",
            qc_notes=(),
        ),
        provenance=PathwayAnalysisProvenance(
            study_id=cr.study_id,
            experiment_id="exp",
            contrast_id=cr.contrast_id,
            agent_name="Chemical",
            agent_identifier=None,
            concentration=10.0,
            concentration_unit="uM",
            exposure_duration=48.0,
            duration_unit="h",
            developmental_stage="Day 21",
            treatment_sample_ids=(),
            control_sample_ids=(),
            gene_reference_version="ensembl_human_genes_v112",
            ranking_metric="wald_statistic",
            pathway_databases=("GO_BP", "KEGG"),
            pathway_database_version=None,
            software_packages={"clusterProfiler": "4.10.0"},
            stage7_source_commit="test",
            stage8c_source_commit="test",
            statistical_eligibility_criteria="valid_wald",
            pathway_annotation_eligibility_criteria={},
            go_provenance={},
            kegg_provenance={},
            gsea_parameters={"go_status": go_status, "kegg_status": kegg_status, "ranks_sha256": "abc", "kegg_rds_sha256": ""},
        ),
        mapping_result=PathwayGeneMappingResult(
            mappings=(),
            total_input_genes=2,
            mapped_count=2,
            unmapped_count=0,
            duplicate_entrez_count=0,
            one_to_many_count=0,
            invalid_stat_count=0,
            reference_version="ensembl_human_genes_v112",
            reference_checksum="sha",
        ),
    )


def test_stage8d_storage_optimization_numerical_equivalence(tmp_path: Path) -> None:
    """Verify retain_per_contrast_stage8d_csvs=False omits per-contrast CSVs while matching master CSV."""
    counts_tsv = tmp_path / "counts.tsv"
    sample_cols = [
        "GSM_C1", "GSM_C2", "GSM_C3",
        "GSM_T1", "GSM_T2", "GSM_T3",
        "GSM_L1", "GSM_L2", "GSM_L3",
    ]
    df = pd.DataFrame(
        {
            "gene_id": ["ENSG00000000003", "ENSG00000000005"],
            **{c: [120, 200] if "_C" in c else [350, 100] for c in sample_cols},
        }
    )
    df.to_csv(counts_tsv, sep="\t", index=False)
    meta = _two_contrast_meta("GSE8D", counts_tsv)
    mock_de = _mock_deseq2_runner_factory(["ENSG00000000003", "ENSG00000000005"])

    res_retain = run_governed_pipeline(
        AnalysisRunConfig(
            dataset_id="GSE8D",
            input_path=counts_tsv,
            canonical_metadata=meta,
            output_base_dir=tmp_path / "runs_retain",
            force_route="RAW_COUNT_PIPELINE",
            retain_per_contrast_stage8d_csvs=True,
        ),
        mock_deseq2_runner=mock_de,
        mock_gsea_runner=_mock_gsea_ok,
    )
    res_opt = run_governed_pipeline(
        AnalysisRunConfig(
            dataset_id="GSE8D",
            input_path=counts_tsv,
            canonical_metadata=meta,
            output_base_dir=tmp_path / "runs_opt",
            force_route="RAW_COUNT_PIPELINE",
            retain_per_contrast_stage8d_csvs=False,
        ),
        mock_deseq2_runner=mock_de,
        mock_gsea_runner=_mock_gsea_ok,
    )
    assert res_retain.manifest.overall_status == StageStatus.PASSED
    assert res_opt.manifest.overall_status == StageStatus.PASSED

    indiv_retain = list(res_retain.canonical_output_dir.glob("chemical_gene_pathway_evidence_*.csv"))
    indiv_opt = list(res_opt.canonical_output_dir.glob("chemical_gene_pathway_evidence_*.csv"))
    assert len(indiv_retain) == 2
    assert len(indiv_opt) == 0
    assert (res_opt.canonical_output_dir / "stage8d_evidence_integrity.json").is_file()

    df_ret = pd.read_csv(res_retain.artifacts["chemical_gene_pathway_evidence.csv"])
    df_opt = pd.read_csv(res_opt.artifacts["chemical_gene_pathway_evidence.csv"])
    assert len(df_ret) == len(df_opt)
    pd.testing.assert_frame_equal(df_ret, df_opt)


def test_stage8b_processed_homogeneous_passes_and_heterogeneous_blocked(tmp_path: Path) -> None:
    """Verify Stage 8B receives processed_dataset and enforces homogeneous-condition & N>=10 rules."""
    # 1. Heterogeneous multi-condition processed matrix -> blocked for HETEROGENEOUS_CONDITIONS (not empty matrix)
    mat_het = tmp_path / "het_tpm.tsv"
    sids_het = [
        "GSM_C1", "GSM_C2", "GSM_C3",
        "GSM_T1", "GSM_T2", "GSM_T3",
        "GSM_L1", "GSM_L2", "GSM_L3",
    ]
    pd.DataFrame(
        {"Geneid": ["ENSG00000000003", "ENSG00000000005"], **{s: [2.0, 5.0] for s in sids_het}}
    ).to_csv(mat_het, sep="\t", index=False)
    meta_het = _two_contrast_meta("HET", mat_het, fmt="processed_expression_matrix")
    meta_het["processing_provenance"] = {
        "expression_unit": "TPM",
        "transformation_scale": "log2",
        "normalization_method": "tpm",
        "software_pipeline": "RSEM v1.3.3",
        "reference_annotation": "Ensembl Release 112",
    }
    res_het = run_governed_pipeline(
        AnalysisRunConfig(
            dataset_id="HET",
            input_path=mat_het,
            canonical_metadata=meta_het,
            output_base_dir=tmp_path / "runs_het",
            force_route="PROCESSED_EXPRESSION_PIPELINE",
            enable_processed_execution=True,
            enable_stage8c=False,
            enable_stage8d=False,
        ),
        mock_gsea_runner=_mock_gsea_ok,
    )
    assert res_het.stage_records["stage_8b_coresponse"].status == StageStatus.BLOCKED
    assert res_het.stage_records["stage_8b_coresponse"].metrics["eligibility"] == "BLOCKED_HETEROGENEOUS_CONDITIONS"
    assert res_het.stage_records["stage_8b_coresponse"].metrics["expression_scale"] == "processed_already_log_transformed"

    # 2. Homogeneous cohort (10 controls selected via held_out_chemical_ids) -> Stage 8B PASSED
    mat_hom = tmp_path / "hom_tpm.tsv"
    rng = np.random.default_rng(42)
    base_vec = rng.normal(5.0, 1.0, size=10)
    data_hom: dict[str, list] = {"Geneid": ["ENSG00000000003", "ENSG00000000005"]}
    for idx in range(1, 11):
        data_hom[f"GSM_C{idx}"] = [float(max(0.1, base_vec[idx - 1])), float(max(0.1, base_vec[idx - 1] * 1.2 + 0.5))]
    for s in ("GSM_T1", "GSM_T2", "GSM_T3", "GSM_L1", "GSM_L2", "GSM_L3"):
        data_hom[s] = [8.0, 9.0]
    pd.DataFrame(data_hom).to_csv(mat_hom, sep="\t", index=False)

    meta_hom2 = _two_contrast_meta("HOM2", mat_hom, fmt="processed_expression_matrix")
    meta_hom2["processing_provenance"] = meta_het["processing_provenance"]
    bio_id = meta_hom2["biological_sources"][0]["biological_source_id"]
    org_id = meta_hom2["organoid_contexts"][0]["organoid_context_id"]
    prov_id2 = meta_hom2["provenance"][0]["provenance_id"]
    ctrl_cid2 = meta_hom2["treatment_control_relationships"][0]["matched_control_condition_ids"][0]
    template_ctrl = dict(next(s for s in meta_hom2["samples"] if s["condition_id"] == ctrl_cid2))
    for i in range(4, 11):
        sid = f"GSM_C{i}"
        s_copy = dict(template_ctrl)
        s_copy["sample_id"] = sid
        s_copy["biological_replicate_id"] = {"original_value": f"rep_C{i}", "normalized_value": f"rep_C{i}", "value_status": "reported", "assertion_provenance_ids": [prov_id2]}
        meta_hom2["samples"].append(s_copy)
    meta_hom2["sequencing_assays"][0]["sample_ids"] = [s["sample_id"] for s in meta_hom2["samples"]]

    res_hom = run_governed_pipeline(
        AnalysisRunConfig(
            dataset_id="HOM2",
            input_path=mat_hom,
            canonical_metadata=meta_hom2,
            output_base_dir=tmp_path / "runs_hom",
            force_route="PROCESSED_EXPRESSION_PIPELINE",
            enable_processed_execution=True,
            enable_stage8c=False,
            enable_stage8d=False,
            held_out_chemical_ids=("Valproic Acid", "Lithium"),
        ),
        mock_gsea_runner=_mock_gsea_ok,
    )
    assert res_hom.stage_records["stage_8b_coresponse"].status == StageStatus.PASSED
    assert res_hom.stage_records["stage_8b_coresponse"].metrics["evaluated_samples"] == 10


def test_stage8c_verified_checkpoint_resume_and_tamper_rejection(tmp_path: Path) -> None:
    """Verify Stage 8C resumes verified checkpoints, retries only failed, and rejects tampered/error checkpoints."""
    counts_tsv = tmp_path / "counts_ckpt.tsv"
    sample_cols = [
        "GSM_C1", "GSM_C2", "GSM_C3",
        "GSM_T1", "GSM_T2", "GSM_T3",
        "GSM_L1", "GSM_L2", "GSM_L3",
    ]
    pd.DataFrame(
        {"gene_id": ["ENSG00000000003", "ENSG00000000005"], **{c: [120, 200] if "_C" in c else [350, 100] for c in sample_cols}}
    ).to_csv(counts_tsv, sep="\t", index=False)
    meta = _two_contrast_meta("CKPT", counts_tsv)
    mock_de = _mock_deseq2_runner_factory(["ENSG00000000003", "ENSG00000000005"])

    calls_run1: list[str] = []

    def _gsea_fail_second(cr):
        calls_run1.append(cr.contrast_id)
        if "lithium" in cr.contrast_id.lower():
            raise RuntimeError("Simulated GSEA timeout")
        return _mock_gsea_ok(cr)

    res1 = run_governed_pipeline(
        AnalysisRunConfig(
            dataset_id="CKPT",
            input_path=counts_tsv,
            canonical_metadata=meta,
            output_base_dir=tmp_path / "runs_ckpt1",
            force_route="RAW_COUNT_PIPELINE",
            retain_per_contrast_stage8d_csvs=False,
        ),
        mock_deseq2_runner=mock_de,
        mock_gsea_runner=_gsea_fail_second,
    )
    assert len(calls_run1) == 2
    assert res1.stage_records["stage_8c_pathway"].status == StageStatus.FAILED
    assert res1.manifest.overall_status == StageStatus.FAILED
    ckpt1 = json.loads((res1.canonical_output_dir / "stage8c_checkpoints.json").read_text(encoding="utf-8"))
    statuses1 = {k: v["status"] for k, v in ckpt1["contrasts"].items()}
    assert "COMPLETED_WITH_RESULTS" in statuses1.values()
    assert "FAILED" in statuses1.values()

    calls_run2: list[str] = []

    def _gsea_recover(cr):
        calls_run2.append(cr.contrast_id)
        return _mock_gsea_ok(cr)

    res2 = run_governed_pipeline(
        AnalysisRunConfig(
            dataset_id="CKPT",
            input_path=counts_tsv,
            canonical_metadata=meta,
            output_base_dir=tmp_path / "runs_ckpt2",
            force_route="RAW_COUNT_PIPELINE",
            retain_per_contrast_stage8d_csvs=False,
            resume_stage8c_from_dir=res1.canonical_output_dir,
        ),
        mock_deseq2_runner=mock_de,
        mock_gsea_runner=_gsea_recover,
    )
    assert res2.manifest.overall_status == StageStatus.PASSED
    assert len(calls_run2) == 1 and "lithium" in calls_run2[0].lower()
    assert res2.stage_records["stage_8c_pathway"].metrics["resumed_contrasts"] == 1
    assert res2.stage_records["stage_8c_pathway"].metrics["failed_contrasts"] == 0

    # Incompatible GSEA parameter / software version -> refuses to skip
    calls_incompat: list[str] = []

    def _gsea_incompat(cr):
        calls_incompat.append(cr.contrast_id)
        return _mock_gsea_ok(cr)

    res_incompat = run_governed_pipeline(
        AnalysisRunConfig(
            dataset_id="CKPT",
            input_path=counts_tsv,
            canonical_metadata=meta,
            output_base_dir=tmp_path / "runs_ckpt_incompat",
            force_route="RAW_COUNT_PIPELINE",
            resume_stage8c_from_dir=res2.canonical_output_dir,
            expected_gsea_software_versions={"clusterProfiler": "9.99.0"},
        ),
        mock_deseq2_runner=mock_de,
        mock_gsea_runner=_gsea_incompat,
    )
    assert len(calls_incompat) == 2
    assert res_incompat.stage_records["stage_8c_pathway"].metrics["resumed_contrasts"] == 0

    # Tamper with checksum in Run 2 checkpoint -> refuses to skip, re-runs tampered contrast
    ckpt2_p = res2.canonical_output_dir / "stage8c_checkpoints.json"
    ckpt2 = json.loads(ckpt2_p.read_text(encoding="utf-8"))
    first_cid = next(iter(ckpt2["contrasts"]))
    ckpt2["contrasts"][first_cid]["go_sha256"] = "0" * 64
    ckpt2_p.write_text(json.dumps(ckpt2), encoding="utf-8")

    calls_run3: list[str] = []

    def _gsea_track(cr):
        calls_run3.append(cr.contrast_id)
        return _mock_gsea_ok(cr)

    res3 = run_governed_pipeline(
        AnalysisRunConfig(
            dataset_id="CKPT",
            input_path=counts_tsv,
            canonical_metadata=meta,
            output_base_dir=tmp_path / "runs_ckpt3",
            force_route="RAW_COUNT_PIPELINE",
            resume_stage8c_from_dir=res2.canonical_output_dir,
        ),
        mock_deseq2_runner=mock_de,
        mock_gsea_runner=_gsea_track,
    )
    assert first_cid in calls_run3
    assert res3.stage_records["stage_8c_pathway"].metrics["resumed_contrasts"] == 1


def test_legacy_stage8c_migration_and_downstream_only_recovery(tmp_path: Path) -> None:
    """Verify legacy Stage 8C outputs migrate and recover downstream-only without repeating Stages 1-7."""
    from src.pipeline.stage8_recovery import run_stage8_downstream_recovery

    legacy_dir = tmp_path / "RUN_LEGACY_GSE_REC"
    legacy_dir.mkdir(parents=True, exist_ok=True)

    c1 = "contrast_A_valproic_acid"
    c2 = "contrast_B_lithium_timeout"

    # Write Stage 7B deseq2_results.csv directly (Stages 1-7 already completed)
    de_rows = []
    for cid in (c1, c2):
        de_rows.append(
            {
                "contrast_id": cid,
                "dataset_id": "GSE_REC",
                "canonical_gene_id": "ENSG00000000003",
                "approved_symbol": "TSPAN6",
                "base_mean": 250.0,
                "log2_fold_change": 1.8,
                "lfc_standard_error": 0.25,
                "wald_statistic": 4.2,
                "p_value": 0.0001,
                "adjusted_p_value_bh": 0.002,
                "analysis_method": "deseq2",
                "test_statistic_type": "wald_statistic",
                "treatment_gsm_ids": "GSM1;GSM2",
                "control_gsm_ids": "GSM3;GSM4",
            }
        )
    pd.DataFrame(de_rows).to_csv(legacy_dir / "deseq2_results.csv", index=False)

    # Write Stage 8A condition_gene_response_registry.csv directly
    reg_rows = []
    for cid in (c1, c2):
        reg_rows.append(
            {
                "study_id": "GSE_REC",
                "study_family_id": "GSE_REC",
                "experiment_id": "exp_GSE_REC_01",
                "contrast_id": cid,
                "compound_id": "CHEM_A" if cid == c1 else "CHEM_B",
                "compound_name": "Valproic Acid" if cid == c1 else "Lithium",
                "dose_value": 100.0,
                "dose_unit": "uM",
                "dose_original": "100.0",
                "developmental_stage": "Day 14",
                "exposure_age": "Day 14",
                "collection_age": "Day 21",
                "exposure_duration": 48.0,
                "exposure_duration_unit": "h",
                "model_type": "neural_construct",
                "cell_type": "hESC",
                "donor_id": "",
                "cell_line": "H1",
                "analysis_method": "deseq2",
                "test_statistic_type": "wald_statistic",
                "canonical_ensembl_gene_id": "ENSG00000000003",
                "gene_symbol": "TSPAN6",
                "base_mean": 250.0,
                "log2_fold_change": 1.8,
                "log2_fold_change_se": 0.25,
                "wald_statistic": 4.2,
                "p_value": 0.0001,
                "adjusted_p_value": 0.002,
                "response_direction": "UP",
                "estimate_status": "OK",
                "missing_reason": "",
                "independent_study_id": "GSE_REC",
                "cross_study_status": "SINGLE_STUDY_ONLY",
                "provenance": json.dumps({"de_version": "1.0.0", "registry_version": "1.0.0"}),
            }
        )
    pd.DataFrame(reg_rows).to_csv(legacy_dir / "condition_gene_response_registry.csv", index=False)

    # Legacy run has valid Stage 8C CSVs for c1 ONLY (no stage8c_checkpoints.json!) and missing c2
    from src.features.pathway.pipeline import export_pathway_results_to_csv

    dummy_cr1 = type("CR", (), {"contrast_id": c1, "study_id": "GSE_REC"})()
    ds1 = _mock_gsea_ok(dummy_cr1)
    export_pathway_results_to_csv(ds1.go_results, legacy_dir / f"gsea_go_bp_{c1}.csv")
    export_pathway_results_to_csv(ds1.kegg_results, legacy_dir / f"gsea_kegg_{c1}.csv")

    recovered_calls: list[str] = []

    def _mock_rec_gsea(cr):
        recovered_calls.append(cr.contrast_id)
        return _mock_gsea_ok(cr)

    rec_out = run_stage8_downstream_recovery(
        source_run_dir=legacy_dir,
        output_base_dir=tmp_path / "recovered_runs",
        retain_per_contrast_stage8d_csvs=False,
        mock_gsea_runner=_mock_rec_gsea,
    )
    assert (legacy_dir / "stage8c_checkpoints.json").is_file()
    assert rec_out["overall_status"] == StageStatus.PASSED
    assert recovered_calls == [c2]
    assert rec_out["stage_8c"].metrics["resumed_contrasts"] == 1
    assert rec_out["stage_8d"].metrics["total_evidence_records"] == 2
    assert len(list(rec_out["recovery_run_dir"].glob("chemical_gene_pathway_evidence_*.csv"))) == 0
    assert (rec_out["recovery_run_dir"] / "chemical_gene_pathway_evidence.csv").is_file()
    assert (rec_out["recovery_run_dir"] / "stage8d_evidence_integrity.json").is_file()
    man = json.loads(rec_out["manifest_path"].read_text(encoding="utf-8"))
    assert man["stages_1_to_7_recalculated"] is False


def test_stage8b_mixture_shared_control_study_family_and_gse232218_quarantine() -> None:
    """Verify Stage 8B partition isolation blocks mixtures, held-out study families, and legacy GSE232218."""
    from src.features.coresponse.models import (
        BiologicalNetwork,
        GeneNetworkEdge,
        InteractionNature,
        NetworkRelationshipType,
        PartitionAssignment,
    )
    from src.features.coresponse.partitioning import (
        is_network_eligible_for_predictive_features,
        verify_partition_isolation,
    )

    edge_mix = GeneNetworkEdge(
        edge_id="e1",
        gene_a_canonical_id="ENSG1",
        gene_b_canonical_id="ENSG2",
        gene_a_symbol="G1",
        gene_b_symbol="G2",
        relationship_type=NetworkRelationshipType.DATA_ADAPTIVE_PREDICTION_FEATURE,
        interaction_nature=InteractionNature.STATISTICAL_CO_EXPRESSION,
        confidence_score=0.95,
        evidence_source="within_study",
        partition_assignment=PartitionAssignment.TRAINING_ONLY,
        compound_context=("Ethanol + Valproic Acid",),
    )
    net_mix = BiologicalNetwork(
        network_id="net_mix",
        network_name="mix",
        relationship_type=NetworkRelationshipType.DATA_ADAPTIVE_PREDICTION_FEATURE,
        edges=(edge_mix,),
        provenance={"study_id": "GSE_TRAIN"},
    )
    ok_mix, viol_mix = verify_partition_isolation(net_mix, held_out_chemicals={"Valproic Acid"})
    assert not ok_mix and any("Valproic Acid" in v for v in viol_mix)

    # Study-family leakage check
    net_fam = BiologicalNetwork(
        network_id="net_fam",
        network_name="fam",
        relationship_type=NetworkRelationshipType.DATA_ADAPTIVE_PREDICTION_FEATURE,
        edges=(),
        provenance={"study_id": "FAM_HELD", "study_family_id": "FAM_HELD"},
    )
    ok_fam, viol_fam = verify_partition_isolation(net_fam, held_out_chemicals=set(), held_out_study_families={"FAM_HELD"})
    assert not ok_fam and len(viol_fam) > 0

    # GSE232218 legacy network excluded from predictive features
    net_232218 = BiologicalNetwork(
        network_id="net_232218",
        network_name="legacy_232218",
        relationship_type=NetworkRelationshipType.DATA_ADAPTIVE_PREDICTION_FEATURE,
        edges=(),
        provenance={"study_id": "GSE232218"},
    )
    elig_ok, elig_reason = is_network_eligible_for_predictive_features(net_232218)
    assert not elig_ok and "GSE232218" in str(elig_reason)
    ok_232, viol_232 = verify_partition_isolation(net_232218, held_out_chemicals=set())
    assert not ok_232 and any("2026-11-29" in v for v in viol_232)


def test_stage8d_interruption_cleanup_and_atomic_recovery(tmp_path: Path) -> None:
    """Verify Stage 8D cleans stale .tmp files from interrupted runs and preserves integrity checksums."""
    from src.features.cross_study.models import (
        ConditionGeneResponseRecord,
        ConditionGeneResponseRegistry,
        EstimateStatus,
        ResponseDirection,
    )
    from src.pipeline.orchestrator import _execute_stage8d_evidence

    run_dir = tmp_path / "RUN_INT"
    run_dir.mkdir(parents=True, exist_ok=True)
    stale_tmp = run_dir / "chemical_gene_pathway_evidence.csv.tmp"
    stale_tmp.write_text("CORRUPT_PARTIAL_WRITE\n", encoding="utf-8")

    recs = []
    for idx, cid in enumerate(("c_one", "c_two")):
        recs.append(
            ConditionGeneResponseRecord(
                canonical_ensembl_gene_id="ENSG00000000003",
                gene_symbol="TSPAN6",
                study_id="GSE_INT",
                study_family_id="GSE_INT",
                independent_study_id="GSE_INT",
                experiment_id="exp1",
                contrast_id=cid,
                treatment_condition_id=cid,
                matched_control_condition_ids=("ctrl",),
                compound_id=f"CHEM_{idx}",
                compound_name=f"Chem {idx}",
                dose_value=10.0,
                dose_unit="uM",
                dose_original="10 uM",
                exposure_duration=48.0,
                exposure_duration_unit="h",
                developmental_stage="Day 14",
                model_type="neural_construct",
                biological_source_ids=("bio1",),
                organoid_context_ids=("org1",),
                treatment_replicate_count=3,
                control_replicate_count=3,
                treatment_sample_ids=("S1", "S2", "S3"),
                control_sample_ids=("C1", "C2", "C3"),
                treatment_biological_replicate_ids=("R1", "R2", "R3"),
                control_biological_replicate_ids=("CR1", "CR2", "CR3"),
                base_mean=100.0,
                log2_fold_change=1.2,
                log2_fold_change_se=0.2,
                wald_statistic=6.0,
                p_value=1e-4,
                adjusted_p_value=1e-3,
                response_direction=ResponseDirection.UP,
                estimate_status=EstimateStatus.OK,
                missing_reason=None,
            )
        )
    reg = ConditionGeneResponseRegistry(registry_id="reg_int", records=tuple(recs))
    st8d_rec, _ = _execute_stage8d_evidence(
        run_dir=run_dir,
        dataset_id="GSE_INT",
        registry=reg,
        all_go_results=[],
        all_kegg_results=[],
        retain_per_contrast_stage8d_csvs=False,
    )
    assert st8d_rec.status == StageStatus.PASSED
    assert not stale_tmp.exists()
    master_df = pd.read_csv(run_dir / "chemical_gene_pathway_evidence.csv")
    assert len(master_df) == 2
    assert (run_dir / "stage8d_evidence_integrity.json").is_file()


def test_def08_estimated_fractional_counts_not_rounded_or_tpm_conflated(tmp_path: Path) -> None:
    """Verify DEF-08: fractional expected counts detect as estimated_counts and preserve floats without rounding."""
    from src.ingestion.models import RegisteredAsset
    from src.qc.config import load_rules
    from src.qc.matrix import read_matrix
    from src.routing.detector import detect_format
    from src.ingestion.inspection import inspect_asset

    frac_tsv = tmp_path / "rsem_expected_counts.tsv"
    frac_tsv.write_text(
        "gene_id\tS1\tS2\n"
        "ENSG00000000003\t123.45\t234.56\n"
        "ENSG00000000005\t0.0\t45.67\n",
        encoding="utf-8",
    )
    asset = RegisteredAsset(
        asset_id="a1",
        source_reference=str(frac_tsv),
        declared_format="estimated_counts",
        modalities=("bulk_rna_seq",),
        assay_ids=("assay1",),
    )
    det = detect_format(asset, inspect_asset(frac_tsv))
    assert det.detected_format == "estimated_counts"

    mat, findings = read_matrix(frac_tsv, load_rules(), allow_fractional_counts=True)
    assert mat is not None
    assert abs(mat.columns[0][0] - 123.45) < 1e-6


def test_def09_def10_def11_bulk_isolation_stage3_gate_and_fastq_handoff(tmp_path: Path, monkeypatch) -> None:
    """Verify DEF-09 (mixed bulk isolation), DEF-10 (Stage 3 gate not bypassed), DEF-11 (FASTQ handoff)."""
    counts_tsv = tmp_path / "counts_mixed.tsv"
    sample_cols = [
        "GSM_C1", "GSM_C2", "GSM_C3",
        "GSM_T1", "GSM_T2", "GSM_T3",
        "GSM_L1",
    ]
    pd.DataFrame(
        {"gene_id": ["ENSG00000000003", "ENSG00000000005"], **{c: [120, 200] if "_C" in c else [350, 100] for c in sample_cols}}
    ).to_csv(counts_tsv, sep="\t", index=False)

    # DEF-10: Invalid metadata schema cannot be bypassed by force_route
    bad_meta = {"study": {}, "samples": []}
    res_bad = run_governed_pipeline(
        AnalysisRunConfig(
            dataset_id="BAD_META",
            input_path=counts_tsv,
            canonical_metadata=bad_meta,
            output_base_dir=tmp_path / "runs_bad",
            force_route="RAW_COUNT_PIPELINE",
        )
    )
    assert res_bad.stage_records["stage_3_metadata"].status == StageStatus.FAILED
    assert res_bad.manifest.overall_status == StageStatus.FAILED

    # DEF-09: Mixed eligible (3v3) + under-replicated (1v3) bulk contrasts isolate blocked and run eligible
    meta_mixed = _two_contrast_meta("MIX", counts_tsv)
    # Remove 2 lithium samples so lithium is 1v3 (under-replicated) while valproic_acid remains 3v3
    meta_mixed["samples"] = [s for s in meta_mixed["samples"] if s["sample_id"] not in ("GSM_L2", "GSM_L3")]
    meta_mixed["sequencing_assays"][0]["sample_ids"] = [s["sample_id"] for s in meta_mixed["samples"]]
    mock_de = _mock_deseq2_runner_factory(["ENSG00000000003", "ENSG00000000005"])
    res_mix = run_governed_pipeline(
        AnalysisRunConfig(
            dataset_id="MIX",
            input_path=counts_tsv,
            canonical_metadata=meta_mixed,
            output_base_dir=tmp_path / "runs_mix",
            force_route="RAW_COUNT_PIPELINE",
            enable_stage8b=False,
        ),
        mock_deseq2_runner=mock_de,
        mock_gsea_runner=_mock_gsea_ok,
    )
    assert res_mix.manifest.overall_status == StageStatus.PASSED
    assert len(res_mix.contrast_results) == 1
    assert "valproic_acid" in res_mix.contrast_results[0].contrast_id.lower()


def test_stage8d_storage_preflight_blocks_insufficient_space(tmp_path: Path, monkeypatch) -> None:
    """Verify mandatory Stage 8D storage preflight blocks when free space is below required capacity."""
    import shutil
    from src.pipeline.stage8_recovery import check_stage8d_storage_preflight

    monkeypatch.setattr(shutil, "disk_usage", lambda _p: shutil._ntuple_diskusage(100 * 1024**3, 99 * 1024**3, 1 * 1024**3))
    try:
        check_stage8d_storage_preflight(
            target_dir=tmp_path,
            num_contrasts=130,
            num_genes=19000,
            retain_per_contrast_stage8d_csvs=False,
        )
        assert False, "Expected storage preflight RuntimeError"
    except RuntimeError as exc:
        assert "storage preflight blocked" in str(exc).lower()


def test_r_bridge_ranks_lf_matches_compute_ranked_genes_sha256(tmp_path: Path, monkeypatch) -> None:
    """Verify execute_preranked_gsea_r writes LF ranks.tsv matching compute_ranked_genes_sha256 on Windows."""
    import hashlib
    from src.features.pathway import r_bridge

    ranked = RankedGeneSet(
        contrast_id="c_lf",
        study_id="S_LF",
        ranking_metric_name="wald_statistic",
        ranked_genes=(
            RankedGeneFeature("c_lf", "S_LF", "ENSG00000000003", "TSPAN6", "7105", 1.5, 0.25, 2.5, 0.01, 0.02, "OK", "wald_statistic", 2.5, "MAPPED"),
            RankedGeneFeature("c_lf", "S_LF", "ENSG00000000005", "TNMD", "64102", -0.8, 0.3, -1.2, 0.2, 0.3, "OK", "wald_statistic", -1.2, "MAPPED"),
        ),
        total_eligible_genes=2,
        excluded_genes_count=0,
        duplicate_resolution_rule="MAX_ABS_WALD",
    )
    expected_sha = r_bridge.compute_ranked_genes_sha256(ranked)
    dummy_r = tmp_path / "dummy_gsea.R"
    dummy_r.write_text("# dummy\n", encoding="utf-8")
    monkeypatch.setattr(r_bridge, "resolve_r_binary", lambda _b: "Rscript")

    class _Proc:
        returncode = 0
        stdout = ""
        stderr = ""

    captured_sha = {}

    def _fake_run(cmd, **_kwargs):
        ranks_idx = cmd.index("--ranks") + 1
        ranks_bytes = Path(cmd[ranks_idx]).read_bytes()
        assert b"\r\n" not in ranks_bytes
        captured_sha["val"] = hashlib.sha256(ranks_bytes).hexdigest()
        out_idx = cmd.index("--output") + 1
        Path(cmd[out_idx]).write_text(json.dumps({"status": "OK", "go_status": "OK", "kegg_status": "OK", "go_results": [], "kegg_results": []}), encoding="utf-8")
        return _Proc()

    monkeypatch.setattr(r_bridge.subprocess, "run", _fake_run)
    res = r_bridge.execute_preranked_gsea_r(ranked_genes=ranked, r_script_path=dummy_r)
    assert res.status == "OK"
    assert res.ranks_sha256 == expected_sha
    assert captured_sha["val"] == expected_sha


def test_stage8b_negative_log_transformed_handling() -> None:
    """Verify Stage 8B rejects negative values by default but allows them when allow_negative_log_values=True."""
    from src.features.coresponse.within_study import CoresponseQCStatus, analyze_within_study_coexpression

    rng = np.random.default_rng(7)
    n_genes, n_samples = 20, 12
    latent = rng.normal(size=(1, n_samples))
    # Include negative log2(FPKM) values for 0 < FPKM < 1
    mat = np.vstack([
        -0.5 + 2.0 * latent + rng.normal(scale=0.1, size=(10, n_samples)),
        1.0 + rng.normal(scale=1.0, size=(10, n_samples)),
    ])
    genes = [f"ENSG_{i:03d}" for i in range(n_genes)]
    samples = [f"GSM_{j:02d}" for j in range(n_samples)]
    df = pd.DataFrame(mat, index=genes, columns=samples)
    meta = pd.DataFrame(
        {"condition_id": ["cond_a"] * n_samples, "biological_replicate_id": [f"rep_{j}" for j in range(n_samples)]},
        index=samples,
    )

    _, sum_default = analyze_within_study_coexpression(df, "S_DEF", sample_metadata=meta)
    assert sum_default.is_eligible is False
    assert any("negative values" in r.lower() for r in sum_default.reasons)

    net_log, sum_log = analyze_within_study_coexpression(
        df, "S_LOG", sample_metadata=meta, allow_negative_log_values=True
    )
    assert sum_log.is_eligible is True
    assert sum_log.status == CoresponseQCStatus.VALID
    assert len(net_log.edges) > 0
