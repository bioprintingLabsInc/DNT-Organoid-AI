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
    meta_het = _two_contrast_meta("HET", mat_het, fmt="tpm")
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
    for idx in range(10):
        data_hom[f"GSM_HOM2_C{idx + 1}"] = [float(max(0.1, base_vec[idx])), float(max(0.1, base_vec[idx] * 1.2 + 0.5))]
    for s in ("GSM_T1", "GSM_T2", "GSM_T3", "GSM_L1", "GSM_L2", "GSM_L3"):
        data_hom[s] = [8.0, 9.0]
    pd.DataFrame(data_hom).to_csv(mat_hom, sep="\t", index=False)

    meta_hom2 = _two_contrast_meta("HOM2", mat_hom, fmt="tpm")
    meta_hom2["processing_provenance"] = meta_het["processing_provenance"]
    bio_id = meta_hom2["biological_sources"][0]["biological_source_id"]
    org_id = meta_hom2["organoid_contexts"][0]["organoid_context_id"]
    prov_id2 = meta_hom2["provenance"][0]["provenance_id"]
    ctrl_cid2 = meta_hom2["treatment_control_relationships"][0]["matched_control_condition_ids"][0]
    meta_hom2["samples"] = [s for s in meta_hom2["samples"] if s["condition_id"] != ctrl_cid2]
    for i in range(1, 11):
        sid = f"GSM_HOM2_C{i}"
        meta_hom2["samples"].append(
            {
                "sample_id": sid,
                "experiment_id": "exp_HOM2_01",
                "condition_id": ctrl_cid2,
                "biological_source_id": bio_id,
                "organoid_context_id": org_id,
                "biological_replicate_id": {"original_value": f"rep_C{i}", "normalized_value": f"rep_C{i}", "value_status": "reported", "assertion_provenance_ids": [prov_id2]},
                "developmental_age_or_stage_at_collection": {"original_value": "Day 21", "normalized_value": "Day 21", "value_status": "reported", "assertion_provenance_ids": [prov_id2]},
                "collection_time_relative_to_exposure": {"original_value": "48 hours", "normalized_value": "48 hours", "value_status": "reported", "assertion_provenance_ids": [prov_id2]},
                "metadata_validation_status": "not_validated",
            }
        )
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
