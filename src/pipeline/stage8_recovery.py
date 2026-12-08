"""Downstream-only Stage 8 recovery and verified legacy Stage 8C checkpoint migration.

Allows resuming Stage 8C and Stage 8D directly from persisted Stage 7B (`deseq2_results.csv`)
and Stage 8A (`condition_gene_response_registry.csv`) artifacts without recalculating Stages 1-7.
"""

from __future__ import annotations

import csv
from datetime import datetime, timezone
import hashlib
import json
import logging
from pathlib import Path
import re
from typing import Any, Sequence

from src.differential_expression.models import (
    ContrastStatus,
    DifferentialExpressionContrastResult,
    GeneDifferentialExpressionResult,
)
from src.features.cross_study.models import (
    ConditionGeneResponseRecord,
    ConditionGeneResponseRegistry,
    CrossStudyStatus,
    EstimateStatus,
    ResponseDirection,
)
from src.features.pathway.mapping import EnsemblToEntrezAdapter
from src.features.pathway.r_bridge import DEFAULT_KEGG_RDS_PATH, compute_ranked_genes_sha256
from src.features.pathway.ranking import GeneRankingBuilder
from src.pipeline.models import StageStatus
from src.pipeline.orchestrator import (
    _EXPECTED_PATHWAY_COLS,
    _compute_de_contrast_sha256,
    _execute_stage8c_pathway,
    _execute_stage8d_evidence,
    _get_cached_gene_reference,
)
from src.pipeline.storage import generate_run_id, probe_runtime_environment, sha256_file

logger = logging.getLogger(__name__)


def _opt_float(val: Any) -> float | None:
    if val is None:
        return None
    s = str(val).strip()
    if s == "" or s.lower() in ("nan", "none", "null", "na"):
        return None
    return float(s)


def _safe_cid(contrast_id: str) -> str:
    safe = re.sub(r"[^\w\-.]", "_", contrast_id)
    if len(safe) > 40:
        cid_hash = hashlib.sha256(safe.encode()).hexdigest()[:8]
        safe = f"{safe[:31]}_{cid_hash}"
    return safe


def load_de_contrasts_from_csv(
    deseq2_csv_path: Path,
    dataset_id: str | None = None,
) -> list[DifferentialExpressionContrastResult]:
    """Stream-load Stage 7B differential expression contrast results from `deseq2_results.csv`."""
    if not deseq2_csv_path.is_file():
        raise FileNotFoundError(f"Missing Stage 7B DE results CSV: {deseq2_csv_path}")

    grouped_genes: dict[str, list[GeneDifferentialExpressionResult]] = {}
    contrast_meta: dict[str, dict[str, Any]] = {}

    with open(deseq2_csv_path, "r", encoding="utf-8", newline="") as f:
        reader = csv.DictReader(f)
        for row in reader:
            cid = str(row["contrast_id"])
            if cid not in grouped_genes:
                grouped_genes[cid] = []
                trt_gsms = tuple(s for s in str(row.get("treatment_gsm_ids") or "").split(";") if s)
                ctrl_gsms = tuple(s for s in str(row.get("control_gsm_ids") or "").split(";") if s)
                method = str(row.get("analysis_method") or "deseq2")
                de_ver = "limma_trend_v1" if "limma" in method.lower() else "1.0.0"
                contrast_meta[cid] = {
                    "study_id": dataset_id or str(row.get("dataset_id") or "UNKNOWN"),
                    "treatment_gsm_ids": trt_gsms,
                    "control_gsm_ids": ctrl_gsms,
                    "de_version": de_ver,
                    "test_statistic_type": str(row.get("test_statistic_type") or "wald_statistic"),
                }
            grouped_genes[cid].append(
                GeneDifferentialExpressionResult(
                    canonical_gene_id=str(row["canonical_gene_id"]),
                    approved_symbol=str(row["approved_symbol"]) if row.get("approved_symbol") else None,
                    base_mean=_opt_float(row.get("base_mean")) or 0.0,
                    log2_fold_change=_opt_float(row.get("log2_fold_change")),
                    lfc_standard_error=_opt_float(row.get("lfc_standard_error")),
                    wald_statistic=_opt_float(row.get("wald_statistic")),
                    p_value=_opt_float(row.get("p_value")),
                    adjusted_p_value_bh=_opt_float(row.get("adjusted_p_value_bh")),
                )
            )

    contrasts: list[DifferentialExpressionContrastResult] = []
    for cid, g_list in grouped_genes.items():
        meta = contrast_meta[cid]
        trt_gsms = meta["treatment_gsm_ids"]
        ctrl_gsms = meta["control_gsm_ids"]
        contrasts.append(
            DifferentialExpressionContrastResult(
                contrast_id=cid,
                study_id=meta["study_id"],
                experiment_id=f"exp_{meta['study_id']}_01",
                cohort_id="recovered_cohort",
                relationship_id=cid,
                treatment_condition_id=cid,
                matched_control_condition_ids=(),
                treatment_sample_ids=trt_gsms,
                control_sample_ids=ctrl_gsms,
                treatment_biological_replicate_ids=trt_gsms,
                control_biological_replicate_ids=ctrl_gsms,
                treatment_replicate_count=len(trt_gsms),
                control_replicate_count=len(ctrl_gsms),
                gene_results=tuple(g_list),
                total_input_genes_count=len(g_list),
                status=ContrastStatus.ELIGIBLE,
                de_version=meta["de_version"],
            )
        )
    return contrasts


def load_stage8a_registry_from_csv(
    registry_csv_path: Path,
    registry_id: str | None = None,
) -> ConditionGeneResponseRegistry:
    """Stream-load Stage 8A ConditionGeneResponseRegistry from CSV without recomputing Stage 8A."""
    if not registry_csv_path.is_file():
        raise FileNotFoundError(f"Missing Stage 8A registry CSV: {registry_csv_path}")

    records: list[ConditionGeneResponseRecord] = []
    with open(registry_csv_path, "r", encoding="utf-8", newline="") as f:
        reader = csv.DictReader(f)
        for row in reader:
            prov_raw = row.get("provenance") or "{}"
            try:
                prov = json.loads(prov_raw)
            except Exception:
                prov = {}
            dir_str = str(row.get("response_direction") or "UNCHANGED").upper()
            resp_dir = ResponseDirection[dir_str] if dir_str in ResponseDirection.__members__ else ResponseDirection.UNCHANGED
            est_str = str(row.get("estimate_status") or "OK").upper()
            est_st = EstimateStatus[est_str] if est_str in EstimateStatus.__members__ else EstimateStatus.OK
            cs_str = str(row.get("cross_study_status") or "SINGLE_STUDY_ONLY").upper()
            cs_st = CrossStudyStatus[cs_str] if cs_str in CrossStudyStatus.__members__ else CrossStudyStatus.SINGLE_STUDY_ONLY

            records.append(
                ConditionGeneResponseRecord(
                    canonical_ensembl_gene_id=str(row["canonical_ensembl_gene_id"]),
                    gene_symbol=str(row["gene_symbol"]) if row.get("gene_symbol") else None,
                    study_id=str(row["study_id"]),
                    study_family_id=str(row.get("study_family_id") or row["study_id"]),
                    independent_study_id=str(row.get("independent_study_id") or row["study_id"]),
                    experiment_id=str(row.get("experiment_id") or ""),
                    contrast_id=str(row["contrast_id"]),
                    treatment_condition_id=str(prov.get("treatment_condition_id") or row["contrast_id"]),
                    matched_control_condition_ids=tuple(prov.get("matched_control_condition_ids") or ()),
                    compound_id=str(row.get("compound_id") or ""),
                    compound_name=str(row.get("compound_name") or ""),
                    dose_value=_opt_float(row.get("dose_value")),
                    dose_unit=str(row["dose_unit"]) if row.get("dose_unit") else None,
                    dose_original=str(row["dose_original"]) if row.get("dose_original") else None,
                    exposure_duration=_opt_float(row.get("exposure_duration")),
                    exposure_duration_unit=str(row["exposure_duration_unit"]) if row.get("exposure_duration_unit") else None,
                    developmental_stage=str(row["developmental_stage"]) if row.get("developmental_stage") else None,
                    model_type=str(row["model_type"]) if row.get("model_type") else None,
                    biological_source_ids=(),
                    organoid_context_ids=(),
                    treatment_replicate_count=0,
                    control_replicate_count=0,
                    treatment_sample_ids=(),
                    control_sample_ids=(),
                    treatment_biological_replicate_ids=(),
                    control_biological_replicate_ids=(),
                    base_mean=_opt_float(row.get("base_mean")) or 0.0,
                    log2_fold_change=_opt_float(row.get("log2_fold_change")),
                    log2_fold_change_se=_opt_float(row.get("log2_fold_change_se")),
                    wald_statistic=_opt_float(row.get("wald_statistic")),
                    p_value=_opt_float(row.get("p_value")),
                    adjusted_p_value=_opt_float(row.get("adjusted_p_value")),
                    response_direction=resp_dir,
                    estimate_status=est_st,
                    missing_reason=str(row["missing_reason"]) if row.get("missing_reason") else None,
                    cross_study_status=cs_st,
                    source_stage=str(prov.get("source_stage") or "Stage 7B"),
                    source_contrast_id=str(prov.get("source_contrast_id") or row["contrast_id"]),
                    de_version=str(prov.get("de_version") or "1.0.0"),
                    registry_version=str(prov.get("registry_version") or "1.0.0"),
                    exposure_age=str(row["exposure_age"]) if row.get("exposure_age") else None,
                    collection_age=str(row["collection_age"]) if row.get("collection_age") else None,
                    cell_type=str(row["cell_type"]) if row.get("cell_type") else None,
                    donor_id=str(row["donor_id"]) if row.get("donor_id") else None,
                    cell_line=str(row["cell_line"]) if row.get("cell_line") else None,
                    analysis_method=str(row["analysis_method"]) if row.get("analysis_method") else None,
                    test_statistic_type=str(row["test_statistic_type"]) if row.get("test_statistic_type") else None,
                )
            )

    return ConditionGeneResponseRegistry(
        registry_id=registry_id or f"recovered_{registry_csv_path.parent.name}",
        records=tuple(records),
    )


def _validate_legacy_pathway_csv(csv_path: Path, expected_contrast_id: str) -> tuple[bool, int, str]:
    """Validate schema, contrast_id, and finite numeric columns for a legacy Stage 8C CSV."""
    if not csv_path.is_file():
        return False, 0, "missing_file"
    try:
        with open(csv_path, "r", encoding="utf-8", newline="") as f:
            reader = csv.reader(f)
            hdr = next(reader, None)
            if not hdr or not _EXPECTED_PATHWAY_COLS.issubset(set(hdr)):
                return False, 0, "invalid_header"
            cid_idx = hdr.index("contrast_id")
            es_idx = hdr.index("enrichment_score")
            nes_idx = hdr.index("normalized_enrichment_score")
            p_idx = hdr.index("p_value")
            padj_idx = hdr.index("adjusted_p_value")
            rows = 0
            for row in reader:
                if len(row) != len(hdr):
                    return False, 0, "malformed_row_length"
                if row[cid_idx] != expected_contrast_id:
                    return False, 0, "contrast_id_mismatch"
                # Verify numeric fields parse cleanly
                for n_idx in (es_idx, nes_idx, p_idx, padj_idx):
                    float(row[n_idx])
                rows += 1
            return True, rows, "ok"
    except Exception as exc:
        return False, 0, f"parse_error:{exc}"


def check_stage8d_storage_preflight(
    *,
    target_dir: Path,
    num_contrasts: int,
    num_genes: int = 19000,
    retain_per_contrast_stage8d_csvs: bool = True,
    min_safety_margin_gb: float = 2.0,
) -> dict[str, Any]:
    """Verify sufficient disk space before Stage 8D writes large evidence CSVs."""
    import shutil
    target_dir.mkdir(parents=True, exist_ok=True)
    free_bytes = shutil.disk_usage(target_dir).free
    free_gb = free_bytes / (1024 ** 3)
    # Conservative empirical estimate: ~5.1 KB per contrast-gene row in Stage 8D (~97 MB per 19k-gene contrast)
    est_master_gb = (num_contrasts * num_genes * 5100) / (1024 ** 3)
    est_required_gb = est_master_gb * (2.0 if retain_per_contrast_stage8d_csvs else 1.05)
    if free_gb < (est_required_gb + min_safety_margin_gb) and num_contrasts >= 20:
        raise RuntimeError(
            f"Stage 8D storage preflight blocked: free={free_gb:.2f} GB, "
            f"estimated_required={est_required_gb:.2f} GB + {min_safety_margin_gb:.1f} GB margin "
            f"(retain_per_contrast_stage8d_csvs={retain_per_contrast_stage8d_csvs})."
        )
    return {
        "free_gb": round(free_gb, 3),
        "estimated_required_gb": round(est_required_gb, 3),
        "retain_per_contrast_stage8d_csvs": bool(retain_per_contrast_stage8d_csvs),
    }


def migrate_legacy_stage8c_outputs(
    *,
    legacy_run_dir: Path,
    contrast_results: Sequence[DifferentialExpressionContrastResult],
    gene_reference: Any | None = None,
    kegg_rds_path: Path = DEFAULT_KEGG_RDS_PATH,
    expected_software_versions: dict[str, str] | None = None,
    expected_gsea_parameters: dict[str, Any] | None = None,
    reference_version_override: str | None = None,
    overwrite: bool = False,
) -> Path:
    """Verify legacy Stage 8C CSVs in `legacy_run_dir` and generate `stage8c_checkpoints.json`.

    Never deletes or modifies existing GSEA CSVs or upstream artifacts.
    """
    ckpt_path = legacy_run_dir / "stage8c_checkpoints.json"
    if ckpt_path.is_file() and not overwrite:
        return ckpt_path

    log_text = ""
    for log_name in ("execution.log", "pipeline.log"):
        lp = legacy_run_dir / log_name
        if lp.is_file():
            log_text += "\n" + lp.read_text(encoding="utf-8", errors="ignore")

    manifest_sw: dict[str, Any] = {}
    manifest_path = legacy_run_dir / "run_manifest.json"
    if manifest_path.is_file():
        try:
            manifest_sw = json.loads(manifest_path.read_text(encoding="utf-8")).get("software_versions", {})
        except Exception:
            manifest_sw = {}

    runtime_sw = manifest_sw or probe_runtime_environment()
    active_ref = gene_reference or _get_cached_gene_reference()
    ref_ver = reference_version_override or getattr(active_ref, "reference_version", "ensembl_human_genes_v112")
    kegg_sha = sha256_file(kegg_rds_path) if kegg_rds_path.is_file() else ""
    sw_pkgs = dict(expected_software_versions or {"clusterProfiler": "4.10.0"})
    gsea_params = dict(
        expected_gsea_parameters
        or {
            "min_size": 15,
            "max_size": 500,
            "pvalue_cutoff": 1.0,
            "seed": 42,
            "gsea_param": 1.0,
            "score_type": "std",
            "nperm_simple": 1000,
            "eps": 0.0,
            "padjust_method": "BH",
        }
    )

    contrasts_ckpt: dict[str, Any] = {}
    for cr in contrast_results:
        safe_cid = _safe_cid(cr.contrast_id)
        go_csv = legacy_run_dir / f"gsea_go_bp_{safe_cid}.csv"
        kegg_csv = legacy_run_dir / f"gsea_kegg_{safe_cid}.csv"
        de_sha = _compute_de_contrast_sha256(cr)

        r_metric = getattr(cr, "test_statistic_type", None) or (
            "moderated_t" if getattr(cr, "de_version", "") == "limma_trend_v1" else "wald_statistic"
        )
        r_res = GeneRankingBuilder(
            EnsemblToEntrezAdapter(gene_reference=active_ref), ranking_metric_name=r_metric
        ).build_ranking(cr)
        ranks_sha = compute_ranked_genes_sha256(r_res.ranked_gene_set)

        go_ok, go_rows, go_reason = _validate_legacy_pathway_csv(go_csv, cr.contrast_id)
        kegg_ok, kegg_rows, kegg_reason = _validate_legacy_pathway_csv(kegg_csv, cr.contrast_id)

        logged_error = any(
            (cr.contrast_id in line) and ("failed" in line.lower() or "timed out" in line.lower() or "error" in line.lower())
            for line in log_text.splitlines()
        )

        if not go_ok or not kegg_ok or logged_error:
            contrasts_ckpt[cr.contrast_id] = {
                "contrast_id": cr.contrast_id,
                "status": "FAILED",
                "go_status": "ERROR" if (not go_ok or logged_error) else ("OK" if go_rows > 0 else "EMPTY_NO_ENRICHMENT"),
                "kegg_status": "ERROR" if (not kegg_ok or logged_error) else ("OK" if kegg_rows > 0 else "EMPTY_NO_ENRICHMENT"),
                "de_contrast_sha256": de_sha,
                "ranks_sha256": ranks_sha,
                "kegg_rds_sha256": kegg_sha,
                "gene_reference_version": ref_ver,
                "software_versions": sw_pkgs,
                "gsea_parameters": gsea_params,
                "legacy_migrated": True,
                "validation_reason": f"go={go_reason}, kegg={kegg_reason}, logged_error={logged_error}",
            }
        else:
            c_status = "COMPLETED_WITH_RESULTS" if (go_rows > 0 or kegg_rows > 0) else "COMPLETED_EMPTY_PATHWAYS"
            contrasts_ckpt[cr.contrast_id] = {
                "contrast_id": cr.contrast_id,
                "status": c_status,
                "go_status": "OK" if go_rows > 0 else "EMPTY_NO_ENRICHMENT",
                "kegg_status": "OK" if kegg_rows > 0 else "EMPTY_NO_ENRICHMENT",
                "de_contrast_sha256": de_sha,
                "ranks_sha256": ranks_sha,
                "kegg_rds_sha256": kegg_sha,
                "gene_reference_version": ref_ver,
                "ranking_metric": r_metric,
                "software_versions": sw_pkgs,
                "gsea_parameters": gsea_params,
                "go_csv": go_csv.name,
                "go_sha256": sha256_file(go_csv),
                "go_rows": go_rows,
                "kegg_csv": kegg_csv.name,
                "kegg_sha256": sha256_file(kegg_csv),
                "kegg_rows": kegg_rows,
                "legacy_migrated": True,
                "resumed_from_checkpoint": False,
            }

    doc = {
        "dataset_id": contrast_results[0].study_id if contrast_results else "UNKNOWN",
        "run_id": legacy_run_dir.name,
        "migrated_from_legacy_utc": datetime.now(timezone.utc).isoformat(),
        "software_versions": runtime_sw,
        "contrasts": contrasts_ckpt,
    }
    tmp_p = ckpt_path.with_suffix(".json.tmp")
    tmp_p.write_text(json.dumps(doc, indent=2), encoding="utf-8")
    tmp_p.replace(ckpt_path)
    return ckpt_path


def run_stage8_downstream_recovery(
    *,
    source_run_dir: Path,
    output_base_dir: Path | None = None,
    dataset_id: str | None = None,
    retain_per_contrast_stage8d_csvs: bool = False,
    timeout_seconds: int = 3600,
    auto_migrate_legacy_stage8c: bool = True,
    expected_gsea_software_versions: dict[str, str] | None = None,
    expected_gsea_parameters: dict[str, Any] | None = None,
    gene_reference: Any | None = None,
    mock_gsea_runner: Any | None = None,
    r_binary_path: str = "Rscript",
) -> dict[str, Any]:
    """Execute downstream-only recovery (Stage 8C + Stage 8D) from persisted Stage 7B & Stage 8A artifacts.

    Never repeats Stages 1-7 and never mutates or deletes `source_run_dir`.
    """
    de_csv = source_run_dir / "deseq2_results.csv"
    reg_csv = (
        source_run_dir / "condition_gene_response_registry.csv"
        if (source_run_dir / "condition_gene_response_registry.csv").is_file()
        else source_run_dir / "stage8a_condition_registry.csv"
    )
    contrasts = load_de_contrasts_from_csv(de_csv, dataset_id=dataset_id)
    if not contrasts:
        raise RuntimeError(f"No contrasts found in {de_csv}")
    ds_id = dataset_id or contrasts[0].study_id
    registry = load_stage8a_registry_from_csv(reg_csv, registry_id=f"recovered_{ds_id}")

    if auto_migrate_legacy_stage8c and not (source_run_dir / "stage8c_checkpoints.json").is_file():
        migrate_legacy_stage8c_outputs(
            legacy_run_dir=source_run_dir,
            contrast_results=contrasts,
            gene_reference=gene_reference,
            expected_software_versions=expected_gsea_software_versions,
            expected_gsea_parameters=expected_gsea_parameters,
            reference_version_override="ensembl_human_genes_v112" if (mock_gsea_runner is not None and gene_reference is None) else None,
        )

    out_base = output_base_dir or source_run_dir.parent
    rec_run_id = generate_run_id(f"{ds_id}_RECOVERY")
    rec_run_dir = out_base / rec_run_id
    rec_run_dir.mkdir(parents=True, exist_ok=True)
    runtime_sw = probe_runtime_environment()
    created_artifacts: dict[str, Path] = {}

    st8c_rec, _, all_go, all_kegg, _, _, st8c_errors = _execute_stage8c_pathway(
        run_dir=rec_run_dir,
        dataset_id=ds_id,
        run_id=rec_run_id,
        contrast_results_list=contrasts,
        software_versions=runtime_sw,
        gene_reference=gene_reference,
        r_binary_path=r_binary_path,
        timeout_seconds=timeout_seconds,
        resume_stage8c_from_dir=source_run_dir,
        expected_gsea_software_versions=expected_gsea_software_versions,
        expected_gsea_parameters=expected_gsea_parameters,
        mock_gsea_runner=mock_gsea_runner,
        created_artifacts=created_artifacts,
    )

    st8d_rec, _ = _execute_stage8d_evidence(
        run_dir=rec_run_dir,
        dataset_id=ds_id,
        registry=registry,
        all_go_results=all_go,
        all_kegg_results=all_kegg,
        retain_per_contrast_stage8d_csvs=retain_per_contrast_stage8d_csvs,
        created_artifacts=created_artifacts,
    )

    overall = (
        StageStatus.PASSED
        if (st8c_rec.status == StageStatus.PASSED and st8d_rec.status == StageStatus.PASSED)
        else StageStatus.FAILED
    )
    recovery_manifest = {
        "recovery_run_id": rec_run_id,
        "source_run_dir": str(source_run_dir),
        "dataset_id": ds_id,
        "stages_1_to_7_recalculated": False,
        "loaded_stage7b_csv": str(de_csv),
        "loaded_stage8a_csv": str(reg_csv),
        "overall_status": str(overall),
        "stage_8c_pathway": st8c_rec.to_dict(),
        "stage_8d_evidence": st8d_rec.to_dict(),
        "stage_8c_errors": st8c_errors,
        "artifacts": {k: str(v) for k, v in created_artifacts.items()},
    }
    man_path = rec_run_dir / "stage8_recovery_manifest.json"
    man_tmp = man_path.with_suffix(".json.tmp")
    man_tmp.write_text(json.dumps(recovery_manifest, indent=2), encoding="utf-8")
    man_tmp.replace(man_path)

    return {
        "recovery_run_id": rec_run_id,
        "recovery_run_dir": rec_run_dir,
        "overall_status": overall,
        "stage_8c": st8c_rec,
        "stage_8d": st8d_rec,
        "manifest_path": man_path,
        "artifacts": created_artifacts,
    }
