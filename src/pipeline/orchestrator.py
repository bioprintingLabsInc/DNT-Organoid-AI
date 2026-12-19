"""Unified governed pipeline orchestrator for DNT-Organoid-AI.

Connects Stages 1 through 8 into one governed execution workflow:
- Routes input files via canonical RouteExecutionPlan.
- Enforces strict biological replication guards (n >= 2) before DESeq2.
- Respects Stage 8 data eligibility (single-contrast Stage 8B blocked, GSEA universe reconciliation).
- Quarantines independent DNT reference labels to prevent data leakage.
- Saves all outputs to canonical run-isolated directories (outputs/runs/<RUN_ID>/).
- Preserves GSM sample accessions and metadata across all stages and feature records.
"""

from __future__ import annotations

from copy import deepcopy
import csv
from dataclasses import asdict
from datetime import datetime, timezone
import hashlib
import json
import logging
import os
from pathlib import Path
import re
import time
from typing import Any

import pandas as pd

from src.differential_expression.models import (
    DifferentialExpressionContrastResult,
    DifferentialExpressionDataset,
)
from src.differential_expression.pipeline import run_differential_expression
from src.differential_expression.published_adapter import ingest_published_deg_table
from src.features.compound_pathway.models import ChemicalGenePathwayEvidenceDataset, PathwayEvidenceStatus
from src.features.compound_pathway.runner import build_stage8d_evidence_pipeline, export_evidence_to_csv
from src.features.coresponse.within_study import (
    CoresponseQCStatus,
    analyze_within_study_coexpression,
)
from src.features.cross_study.models import ConditionGeneResponseRegistry
from src.features.cross_study.qc import audit_registry_qc
from src.features.cross_study.registry import build_condition_gene_response_registry
from src.features.cross_study.serialization import export_registry_to_csv
from src.features.pathway.pipeline import (
    export_pathway_results_to_csv,
    export_retained_non_entrez_genes_to_csv,
    export_statistically_eligible_universe_to_csv,
    run_pathway_enrichment_for_contrast,
)
from src.gene_harmonization.config import load_config as load_harmonization_config
from src.gene_harmonization.harmonizer import harmonize_bulk_counts
from src.gene_harmonization.reference import GeneReference
from src.ingestion.models import Route
from src.metadata.integrity import MetadataIntegrityChecker
from src.metadata.validator import MetadataValidator
from src.normalization.normalizer import normalize_bulk_dataset
from src.normalization.provenance_gate import ingest_processed_expression_matrix
from src.pipeline.models import (
    AnalysisRunConfig,
    AnalysisRunManifest,
    StageExecutionRecord,
    StageStatus,
    UnifiedPipelineResult,
)
from src.pipeline.storage import (
    CanonicalRunStore,
    generate_run_id,
    probe_runtime_environment,
    sha256_file,
)
from src.qc.config import load_rules
from src.qc.matrix import CountMatrix, read_matrix
from src.qc.result import Status as QCStatus
from src.qc.validator import validate_bulk_counts
from src.response_builder.builder import build_response_contrasts
from src.response_builder.models import ContrastStatus
from src.routing.dispatcher import dispatch_route_execution, plan_route_execution
from src.routing.router import _ROUTING_EXECUTION_KEYS


_CACHED_GENE_REF: GeneReference | None = None


def _get_cached_gene_reference() -> GeneReference:
    """Retrieve or load cached GeneReference for Ensembl Release 112."""
    global _CACHED_GENE_REF
    if _CACHED_GENE_REF is None:
        cfg = load_harmonization_config()
        _CACHED_GENE_REF = GeneReference.load_from_config(cfg)
    return _CACHED_GENE_REF


def _quarantine_dnt_labels(metadata: dict[str, Any]) -> tuple[dict[str, Any], list[dict[str, Any]]]:
    """Strictly quarantine any DNT outcome labels or toxicological classifications.
    
    Prevents reference label leakage into Stages 1-8 feature generation.
    Returns (sanitized_metadata, quarantined_records).
    """
    clean_meta = deepcopy(metadata)
    quarantined: list[dict[str, Any]] = []

    if "dnt_reference_evidence" in clean_meta and clean_meta["dnt_reference_evidence"]:
        quarantined.extend(clean_meta["dnt_reference_evidence"])
        clean_meta["dnt_reference_evidence"] = []
    elif "dnt_reference_evidence" not in clean_meta:
        clean_meta["dnt_reference_evidence"] = []

    # Also clean sample records if they carry raw DNT labels
    if "samples" in clean_meta:
        for s in clean_meta["samples"]:
            for k in list(s.keys()):
                if "dnt" in k.lower() or "label" in k.lower() or "toxic" in k.lower():
                    quarantined.append({"sample_id": s.get("sample_id"), "field": k, "value": s.pop(k)})

    return clean_meta, quarantined


def _compute_de_contrast_sha256(_cr: Any) -> str:
    h = hashlib.sha256()
    h.update(str(_cr.contrast_id).encode("utf-8"))
    rows = sorted(
        (
            str(g.canonical_gene_id),
            f"{g.wald_statistic!r}",
            f"{g.p_value!r}",
            f"{g.adjusted_p_value_bh!r}",
        )
        for g in getattr(_cr, "gene_results", ())
    )
    for r_tup in rows:
        h.update("|".join(r_tup).encode("utf-8"))
    return h.hexdigest()


_EXPECTED_PATHWAY_COLS = {
    "contrast_id", "source_database", "pathway_id", "pathway_name",
    "enrichment_score", "normalized_enrichment_score", "p_value",
    "adjusted_p_value", "pathway_size", "direction", "ranking_metric",
}


def _verify_8c_csv(csv_p: Path, exp_cid: str, exp_sha: str, exp_rows: int) -> bool:
    if not csv_p.is_file() or sha256_file(csv_p) != exp_sha:
        return False
    try:
        with open(csv_p, "r", encoding="utf-8", newline="") as f:
            rd = csv.reader(f)
            hdr = next(rd, None)
            if not hdr or not _EXPECTED_PATHWAY_COLS.issubset(set(hdr)):
                return False
            cid_idx = hdr.index("contrast_id")
            cnt = 0
            for row in rd:
                if row[cid_idx] != exp_cid:
                    return False
                cnt += 1
            return cnt == exp_rows
    except Exception:
        return False


def _execute_stage8c_pathway(
    *,
    run_dir: Path,
    dataset_id: str,
    run_id: str,
    contrast_results_list: list[Any],
    software_versions: dict[str, Any],
    gene_reference: Any | None,
    r_binary_path: str,
    timeout_seconds: int,
    resume_stage8c_from_dir: Path | None = None,
    expected_gsea_software_versions: dict[str, str] | None = None,
    expected_gsea_parameters: dict[str, Any] | None = None,
    mock_gsea_runner: Any | None = None,
    created_artifacts: dict[str, Path] | None = None,
    logger: logging.Logger | None = None,
) -> tuple[StageExecutionRecord, Any, list[Any], list[Any], list[Any], list[Any], list[str]]:
    """Execute Stage 8C pathway GSEA with verified checkpoint/resume and strict status reporting."""
    log = logger or logging.getLogger(__name__)
    import shutil
    from src.features.compound_pathway.runner import load_pathway_results_from_csv
    from src.features.pathway.r_bridge import DEFAULT_KEGG_RDS_PATH, compute_ranked_genes_sha256
    from src.features.pathway.ranking import GeneRankingBuilder
    from src.features.pathway.mapping import EnsemblToEntrezAdapter

    artifacts = created_artifacts if created_artifacts is not None else {}
    gsea_dataset: Any = None
    all_go_results: list[Any] = []
    all_kegg_results: list[Any] = []
    all_eligible_universe: list[Any] = []
    all_retained_non_entrez: list[Any] = []
    st8c_errors: list[str] = []

    t0 = time.perf_counter()
    st8c_start = datetime.now(timezone.utc).isoformat()

    ckpt_path = run_dir / "stage8c_checkpoints.json"
    resume_dir = resume_stage8c_from_dir or (run_dir if ckpt_path.exists() else None)
    prior_ckpt_doc: dict[str, Any] = {}
    prior_ckpts: dict[str, dict[str, Any]] = {}
    if resume_dir is not None and (resume_dir / "stage8c_checkpoints.json").is_file():
        try:
            prior_ckpt_doc = json.loads((resume_dir / "stage8c_checkpoints.json").read_text(encoding="utf-8"))
            prior_ckpts = prior_ckpt_doc.get("contrasts", {})
        except Exception:
            prior_ckpt_doc = {}
            prior_ckpts = {}

    active_ref = (gene_reference or _get_cached_gene_reference()) if mock_gsea_runner is None else None
    current_ref_ver = getattr(active_ref, "reference_version", "ensembl_human_genes_v112")
    current_kegg_sha = sha256_file(DEFAULT_KEGG_RDS_PATH) if (mock_gsea_runner is None and DEFAULT_KEGG_RDS_PATH.is_file()) else ""
    default_gsea_params: dict[str, Any] = {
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
    if expected_gsea_parameters:
        default_gsea_params.update(expected_gsea_parameters)

    ckpt_state: dict[str, Any] = {
        "dataset_id": dataset_id,
        "run_id": run_id,
        "software_versions": software_versions,
        "contrasts": {},
    }
    resumed_count = 0
    completed_empty_count = 0
    failed_count = 0

    def _flush_8c_ckpt() -> None:
        tmp_p = ckpt_path.with_suffix(".json.tmp")
        tmp_p.write_text(json.dumps(ckpt_state, indent=2), encoding="utf-8")
        tmp_p.replace(ckpt_path)

    for cr in contrast_results_list:
        safe_cid = re.sub(r"[^\w\-.]", "_", cr.contrast_id)
        if len(safe_cid) > 40:
            cid_hash = hashlib.sha256(safe_cid.encode()).hexdigest()[:8]
            safe_cid = f"{safe_cid[:31]}_{cid_hash}"
        cr_go_path = run_dir / f"gsea_go_bp_{safe_cid}.csv"
        cr_kegg_path = run_dir / f"gsea_kegg_{safe_cid}.csv"
        de_sha = _compute_de_contrast_sha256(cr)

        r_res_cached = None
        current_ranks_sha: str | None = None
        if active_ref is not None:
            r_metric = getattr(cr, "test_statistic_type", None) or (
                "moderated_t" if getattr(cr, "de_version", "") == "limma_trend_v1" else "wald_statistic"
            )
            r_res_cached = GeneRankingBuilder(
                EnsemblToEntrezAdapter(gene_reference=active_ref), ranking_metric_name=r_metric
            ).build_ranking(cr)
            current_ranks_sha = compute_ranked_genes_sha256(r_res_cached.ranked_gene_set)

        prior = prior_ckpts.get(cr.contrast_id)
        can_resume = False
        incompat_reasons: list[str] = []
        if prior is not None and resume_dir is not None:
            if prior.get("status") not in ("COMPLETED_WITH_RESULTS", "COMPLETED_EMPTY_PATHWAYS"):
                incompat_reasons.append(f"status={prior.get('status')}")
            if prior.get("go_status") not in ("OK", "EMPTY_NO_ENRICHMENT"):
                incompat_reasons.append(f"go_status={prior.get('go_status')}")
            if prior.get("kegg_status") not in ("OK", "EMPTY_NO_ENRICHMENT"):
                incompat_reasons.append(f"kegg_status={prior.get('kegg_status')}")
            if prior.get("de_contrast_sha256") != de_sha:
                incompat_reasons.append("de_contrast_sha256_mismatch")
            if current_ranks_sha is not None and prior.get("ranks_sha256") != current_ranks_sha:
                incompat_reasons.append("ranks_sha256_mismatch")
            if not prior.get("ranks_sha256"):
                incompat_reasons.append("missing_ranks_sha256")
            if prior.get("gene_reference_version") != current_ref_ver:
                incompat_reasons.append(f"ref_ver={prior.get('gene_reference_version')}!={current_ref_ver}")
            if mock_gsea_runner is None and prior.get("kegg_rds_sha256", "") != current_kegg_sha:
                incompat_reasons.append("kegg_rds_sha256_mismatch")
            prior_sw = dict(prior.get("software_versions") or {})
            if not prior_sw:
                incompat_reasons.append("missing_software_versions")
            elif expected_gsea_software_versions:
                for sw_k, sw_v in expected_gsea_software_versions.items():
                    if prior_sw.get(sw_k) != sw_v:
                        incompat_reasons.append(f"software_{sw_k}_mismatch")
            prior_rt_sw = dict(prior_ckpt_doc.get("software_versions") or {})
            if mock_gsea_runner is None and prior_rt_sw.get("r_version") and software_versions.get("r_version"):
                if prior_rt_sw.get("r_version") != software_versions.get("r_version"):
                    incompat_reasons.append("r_version_mismatch")
            prior_params = dict(prior.get("gsea_parameters") or {})
            if expected_gsea_parameters:
                for pk, pv in expected_gsea_parameters.items():
                    if prior_params.get(pk) != pv:
                        incompat_reasons.append(f"param_{pk}_mismatch")
            for pk, pv in default_gsea_params.items():
                if pk in prior_params and prior_params[pk] != pv:
                    incompat_reasons.append(f"param_{pk}_mismatch")

            if not incompat_reasons:
                p_go = resume_dir / str(prior.get("go_csv", ""))
                p_kegg = resume_dir / str(prior.get("kegg_csv", ""))
                if (
                    _verify_8c_csv(p_go, cr.contrast_id, str(prior.get("go_sha256", "")), int(prior.get("go_rows", -1)))
                    and _verify_8c_csv(p_kegg, cr.contrast_id, str(prior.get("kegg_sha256", "")), int(prior.get("kegg_rows", -1)))
                ):
                    can_resume = True
                else:
                    log.info(f"Stage 8C checkpoint artifact verification failed for {cr.contrast_id}; re-running.")
            else:
                log.info(f"Stage 8C checkpoint incompatible for {cr.contrast_id} ({', '.join(incompat_reasons)}); re-running.")

        if can_resume and prior is not None:
            p_go = resume_dir / str(prior["go_csv"])
            p_kegg = resume_dir / str(prior["kegg_csv"])
            if p_go.resolve() != cr_go_path.resolve():
                shutil.copy2(p_go, cr_go_path)
            if p_kegg.resolve() != cr_kegg_path.resolve():
                shutil.copy2(p_kegg, cr_kegg_path)
            loaded_go = load_pathway_results_from_csv(cr_go_path) if int(prior.get("go_rows", 0)) > 0 else []
            loaded_kegg = load_pathway_results_from_csv(cr_kegg_path) if int(prior.get("kegg_rows", 0)) > 0 else []
            all_go_results.extend(loaded_go)
            all_kegg_results.extend(loaded_kegg)
            if r_res_cached is not None:
                all_eligible_universe.extend(r_res_cached.statistically_eligible_universe)
                all_retained_non_entrez.extend(r_res_cached.retained_non_entrez_genes)
            artifacts[cr_go_path.name] = cr_go_path
            artifacts[cr_kegg_path.name] = cr_kegg_path
            resumed_count += 1
            if prior.get("status") == "COMPLETED_EMPTY_PATHWAYS":
                completed_empty_count += 1
            ckpt_state["contrasts"][cr.contrast_id] = {**prior, "resumed_from_checkpoint": True}
            _flush_8c_ckpt()
            log.info(f"Stage 8C resumed verified checkpoint for contrast {cr.contrast_id}.")
            continue

        try:
            if mock_gsea_runner is not None:
                log.info(f"Invoking mock GSEA runner for contrast {cr.contrast_id}.")
                cr_gsea = mock_gsea_runner(cr)
            else:
                log.info(f"Invoking official clusterProfiler preranked GSEA runner for contrast {cr.contrast_id}.")
                cr_gsea = run_pathway_enrichment_for_contrast(
                    contrast=cr,
                    gene_reference=active_ref,
                    r_binary_path=r_binary_path,
                    timeout_seconds=timeout_seconds,
                )
        except Exception as exc:
            log.warning(f"Stage 8C GSEA failed or timed out for contrast {cr.contrast_id}: {exc}")
            st8c_errors.append(f"Contrast {cr.contrast_id}: {exc}")
            failed_count += 1
            ckpt_state["contrasts"][cr.contrast_id] = {
                "contrast_id": cr.contrast_id,
                "status": "FAILED",
                "go_status": "ERROR",
                "kegg_status": "ERROR",
                "de_contrast_sha256": de_sha,
                "ranks_sha256": current_ranks_sha or "",
                "gene_reference_version": current_ref_ver,
                "kegg_rds_sha256": current_kegg_sha,
                "error_message": str(exc),
            }
            _flush_8c_ckpt()
            continue

        if cr_gsea is not None:
            if gsea_dataset is None:
                gsea_dataset = cr_gsea
            all_go_results.extend(cr_gsea.go_results)
            all_kegg_results.extend(cr_gsea.kegg_results)
            all_eligible_universe.extend(cr_gsea.statistically_eligible_universe)
            all_retained_non_entrez.extend(cr_gsea.retained_non_entrez_genes)

            export_pathway_results_to_csv(cr_gsea.go_results, cr_go_path)
            export_pathway_results_to_csv(cr_gsea.kegg_results, cr_kegg_path)
            artifacts[cr_go_path.name] = cr_go_path
            artifacts[cr_kegg_path.name] = cr_kegg_path

            cr_prov = getattr(cr_gsea, "provenance", None)
            gsea_params = dict(getattr(cr_prov, "gsea_parameters", None) or {})
            go_st = str(gsea_params.get("go_status") or ("OK" if cr_gsea.go_results else "EMPTY_NO_ENRICHMENT"))
            kegg_st = str(gsea_params.get("kegg_status") or ("OK" if cr_gsea.kegg_results else "EMPTY_NO_ENRICHMENT"))
            if go_st == "ERROR" or kegg_st == "ERROR":
                c_status = "FAILED"
                failed_count += 1
                st8c_errors.append(f"Contrast {cr.contrast_id}: go_status={go_st}, kegg_status={kegg_st}")
            elif len(cr_gsea.go_results) == 0 and len(cr_gsea.kegg_results) == 0:
                c_status = "COMPLETED_EMPTY_PATHWAYS"
                completed_empty_count += 1
            else:
                c_status = "COMPLETED_WITH_RESULTS"

            ckpt_state["contrasts"][cr.contrast_id] = {
                "contrast_id": cr.contrast_id,
                "status": c_status,
                "go_status": go_st,
                "kegg_status": kegg_st,
                "de_contrast_sha256": de_sha,
                "ranks_sha256": gsea_params.get("ranks_sha256") or (current_ranks_sha or ""),
                "kegg_rds_sha256": gsea_params.get("kegg_rds_sha256", current_kegg_sha),
                "gene_reference_version": getattr(cr_prov, "gene_reference_version", current_ref_ver),
                "ranking_metric": getattr(cr_prov, "ranking_metric", "wald_statistic"),
                "software_versions": dict(getattr(cr_prov, "software_packages", {}) or {}),
                "gsea_parameters": gsea_params,
                "go_csv": cr_go_path.name,
                "go_sha256": sha256_file(cr_go_path),
                "go_rows": len(cr_gsea.go_results),
                "kegg_csv": cr_kegg_path.name,
                "kegg_sha256": sha256_file(cr_kegg_path),
                "kegg_rows": len(cr_gsea.kegg_results),
                "resumed_from_checkpoint": False,
            }
            _flush_8c_ckpt()

    artifacts["stage8c_checkpoints.json"] = ckpt_path
    st8c_dur = time.perf_counter() - t0
    st8c_end = datetime.now(timezone.utc).isoformat()
    completed_total = len(contrast_results_list) - failed_count
    st8c_status = (
        StageStatus.PASSED
        if (
            failed_count == 0
            and len(ckpt_state["contrasts"]) == len(contrast_results_list)
            and (all_go_results or all_kegg_results or completed_empty_count > 0)
        )
        else StageStatus.FAILED
    )

    if all_go_results or all_kegg_results or st8c_status == StageStatus.PASSED:
        go_path = run_dir / "gsea_go_bp_results.csv"
        kegg_path = run_dir / "gsea_kegg_results.csv"
        univ_path = run_dir / "statistically_eligible_universe.csv"
        non_entrez_path = run_dir / "retained_non_entrez_genes.csv"

        export_pathway_results_to_csv(all_go_results, go_path)
        export_pathway_results_to_csv(all_kegg_results, kegg_path)
        export_statistically_eligible_universe_to_csv(all_eligible_universe, univ_path)
        export_retained_non_entrez_genes_to_csv(all_retained_non_entrez, non_entrez_path)

        artifacts["gsea_go_bp_results.csv"] = go_path
        artifacts["gsea_kegg_results.csv"] = kegg_path
        artifacts["statistically_eligible_universe.csv"] = univ_path
        artifacts["retained_non_entrez_genes.csv"] = non_entrez_path

    rec = StageExecutionRecord(
        stage_id="stage_8c_pathway",
        stage_name="Pathway & Signaling GSEA",
        status=st8c_status,
        start_time_utc=st8c_start,
        end_time_utc=st8c_end,
        duration_seconds=st8c_dur,
        output_files=("gsea_go_bp_results.csv", "gsea_kegg_results.csv", "statistically_eligible_universe.csv", "stage8c_checkpoints.json") if (all_go_results or all_kegg_results or st8c_status == StageStatus.PASSED) else ("stage8c_checkpoints.json",),
        metrics={
            "contrasts_evaluated": len(contrast_results_list),
            "completed_contrasts": completed_total,
            "go_pathways": len(all_go_results),
            "kegg_pathways": len(all_kegg_results),
            "eligible_universe": len(all_eligible_universe),
            "resumed_contrasts": resumed_count,
            "completed_empty_contrasts": completed_empty_count,
            "failed_contrasts": failed_count,
        },
        errors=tuple(st8c_errors) if st8c_status == StageStatus.FAILED else (),
    )
    if st8c_status == StageStatus.PASSED:
        log.info(f"Stage 8C GSEA finished across {len(contrast_results_list)} contrasts: {len(all_go_results)} GO BP pathways, {len(all_kegg_results)} KEGG pathways.")
    else:
        log.error(f"Stage 8C GSEA incomplete/failed: {completed_total}/{len(contrast_results_list)} completed, {failed_count} failed.")
    return rec, gsea_dataset, all_go_results, all_kegg_results, all_eligible_universe, all_retained_non_entrez, st8c_errors


def _execute_stage8d_evidence(
    *,
    run_dir: Path,
    dataset_id: str,
    registry: Any,
    all_go_results: list[Any],
    all_kegg_results: list[Any],
    retain_per_contrast_stage8d_csvs: bool,
    created_artifacts: dict[str, Path] | None = None,
    logger: logging.Logger | None = None,
) -> tuple[StageExecutionRecord, Any]:
    """Execute Stage 8D evidence synthesis with atomic writes and verified storage optimization."""
    log = logger or logging.getLogger(__name__)
    import gc
    artifacts = created_artifacts if created_artifacts is not None else {}
    evidence_dataset: Any = None
    t0 = time.perf_counter()
    st8d_start = datetime.now(timezone.utc).isoformat()

    pathway_results_all = list(all_go_results) + list(all_kegg_results) if (all_go_results or all_kegg_results) else []
    pw_status = PathwayEvidenceStatus.AVAILABLE if pathway_results_all else PathwayEvidenceStatus.NOT_AVAILABLE

    distinct_cids = sorted(list({r.contrast_id for r in registry.records}))
    from src.pipeline.stage8_recovery import check_stage8d_storage_preflight
    approx_genes = max(1, len(registry.records) // max(1, len(distinct_cids)))
    preflight_info = check_stage8d_storage_preflight(
        target_dir=run_dir,
        num_contrasts=len(distinct_cids),
        num_genes=approx_genes,
        retain_per_contrast_stage8d_csvs=retain_per_contrast_stage8d_csvs,
    )
    log.info(
        f"Stage 8D storage preflight passed: free={preflight_info['free_gb']} GB, "
        f"est_required={preflight_info['estimated_required_gb']} GB."
    )
    ev_csv_path = run_dir / "chemical_gene_pathway_evidence.csv"
    total_evidence_records = 0
    all_qc_valid = True

    if len(distinct_cids) <= 1:
        ev_dataset, ev_qc = build_stage8d_evidence_pipeline(
            registry=registry,
            pathway_results=pathway_results_all if pathway_results_all else None,
            pathway_status=pw_status,
            contrast_id=None,
            dataset_id=dataset_id,
        )
        evidence_dataset = ev_dataset
        ev_tmp = run_dir / "chemical_gene_pathway_evidence.csv.tmp"
        export_evidence_to_csv(ev_dataset, ev_tmp)
        ev_tmp.replace(ev_csv_path)
        artifacts["chemical_gene_pathway_evidence.csv"] = ev_csv_path
        total_evidence_records = len(ev_dataset.records)
        all_qc_valid = bool(ev_qc.is_valid)

        for c_id in distinct_cids:
            safe_cid = re.sub(r"[^\w\-.]", "_", c_id)
            if len(safe_cid) > 40:
                cid_hash = hashlib.sha256(safe_cid.encode()).hexdigest()[:8]
                safe_cid = f"{safe_cid[:31]}_{cid_hash}"
            c_ev_path = run_dir / f"chemical_gene_pathway_evidence_{safe_cid}.csv"
            if retain_per_contrast_stage8d_csvs:
                export_evidence_to_csv(ev_dataset, c_ev_path)
                artifacts[c_ev_path.name] = c_ev_path
    else:
        pw_by_cid: dict[str, list[Any]] = {}
        for pw in pathway_results_all:
            pw_by_cid.setdefault(pw.contrast_id, []).append(pw)

        ev_csv_tmp = run_dir / "chemical_gene_pathway_evidence.csv.tmp"
        if ev_csv_tmp.exists():
            ev_csv_tmp.unlink()

        total_appended_rows = 0
        stage8d_contrast_integrity: list[dict[str, Any]] = []
        for idx, c_id in enumerate(distinct_cids):
            c_pw = pw_by_cid.get(c_id, [])
            c_pw_status = PathwayEvidenceStatus.AVAILABLE if c_pw else PathwayEvidenceStatus.NOT_AVAILABLE
            c_dataset, c_qc = build_stage8d_evidence_pipeline(
                registry=registry,
                pathway_results=c_pw if c_pw else None,
                pathway_status=c_pw_status,
                contrast_id=c_id,
                dataset_id=dataset_id,
            )
            safe_cid = re.sub(r"[^\w\-.]", "_", c_id)
            if len(safe_cid) > 40:
                cid_hash = hashlib.sha256(safe_cid.encode()).hexdigest()[:8]
                safe_cid = f"{safe_cid[:31]}_{cid_hash}"
            c_ev_path = run_dir / f"chemical_gene_pathway_evidence_{safe_cid}.csv"
            c_ev_tmp = run_dir / f"chemical_gene_pathway_evidence_{safe_cid}.csv.tmp"
            export_evidence_to_csv(c_dataset, c_ev_tmp)
            c_sha = sha256_file(c_ev_tmp)

            appended_rows = 0
            with open(c_ev_tmp, "r", encoding="utf-8") as src_f, open(
                ev_csv_tmp, "w" if idx == 0 else "a", encoding="utf-8"
            ) as dst_f:
                header_line = next(src_f, None)
                if idx == 0 and header_line is not None:
                    dst_f.write(header_line)
                for line in src_f:
                    dst_f.write(line)
                    appended_rows += 1

            if appended_rows != len(c_dataset.records):
                raise RuntimeError(
                    f"Stage 8D row-count mismatch for {c_id}: expected {len(c_dataset.records)}, appended {appended_rows}."
                )
            total_appended_rows += appended_rows
            stage8d_contrast_integrity.append({
                "contrast_id": c_id,
                "rows": appended_rows,
                "sha256": c_sha,
                "retained_individual_csv": bool(retain_per_contrast_stage8d_csvs),
            })

            if retain_per_contrast_stage8d_csvs:
                c_ev_tmp.replace(c_ev_path)
                artifacts[c_ev_path.name] = c_ev_path
            else:
                c_ev_tmp.unlink(missing_ok=True)

            total_evidence_records += len(c_dataset.records)
            all_qc_valid = all_qc_valid and bool(c_qc.is_valid)
            del c_dataset, c_qc
            gc.collect()

        if total_appended_rows != total_evidence_records:
            raise RuntimeError(
                f"Stage 8D combined row-count mismatch: expected {total_evidence_records}, appended {total_appended_rows}."
            )
        ev_csv_tmp.replace(ev_csv_path)
        artifacts["chemical_gene_pathway_evidence.csv"] = ev_csv_path

        stage8d_integrity_path = run_dir / "stage8d_evidence_integrity.json"
        integrity_tmp = stage8d_integrity_path.with_suffix(".json.tmp")
        integrity_tmp.write_text(
            json.dumps(
                {
                    "total_evidence_records": total_evidence_records,
                    "total_appended_rows": total_appended_rows,
                    "master_csv_sha256": sha256_file(ev_csv_path),
                    "retain_per_contrast_stage8d_csvs": bool(retain_per_contrast_stage8d_csvs),
                    "contrasts": stage8d_contrast_integrity,
                },
                indent=2,
            ),
            encoding="utf-8",
        )
        integrity_tmp.replace(stage8d_integrity_path)
        artifacts["stage8d_evidence_integrity.json"] = stage8d_integrity_path

    st8d_dur = time.perf_counter() - t0
    st8d_end = datetime.now(timezone.utc).isoformat()
    rec = StageExecutionRecord(
        stage_id="stage_8d_evidence",
        stage_name="Compound-Gene-Pathway Evidence",
        status=StageStatus.PASSED if all_qc_valid else StageStatus.FAILED,
        start_time_utc=st8d_start,
        end_time_utc=st8d_end,
        duration_seconds=st8d_dur,
        output_files=("chemical_gene_pathway_evidence.csv",),
        metrics={
            "total_evidence_records": total_evidence_records,
            "pathway_evidence_status": str(pw_status),
            "is_qc_valid": all_qc_valid,
            "contrasts_evaluated": len(distinct_cids),
        },
        errors=() if all_qc_valid else ("Stage 8D evidence QC validation failed.",),
    )
    log.info(f"Stage 8D Evidence Synthesis finished: {total_evidence_records} evidence records across {len(distinct_cids)} contrasts.")
    return rec, evidence_dataset


def run_governed_pipeline(
    config: AnalysisRunConfig,
    gene_reference: GeneReference | None = None,
    mock_deseq2_runner: Any = None,
    mock_gsea_runner: Any = None,
) -> UnifiedPipelineResult:
    """Execute the end-to-end governed pipeline across Stages 1-8.
    
    Enforces:
    - Route governance.
    - Lossless GSM accession preservation.
    - Biological replication checks.
    - Non-overwriting run isolation.
    - Complete provenance recording.
    """
    start_time_all = datetime.now(timezone.utc)
    start_iso = start_time_all.isoformat()

    # 1. Initialize Run ID and Directory
    run_id = config.run_id or generate_run_id(config.dataset_id, start_time_all)
    run_store = CanonicalRunStore(config.output_base_dir)
    run_dir = run_store.initialize_run_directory(run_id)

    # 2. Setup run-isolated logger
    log_file = run_dir / "execution.log"
    logger = logging.getLogger(f"pipeline_{run_id}")
    logger.setLevel(logging.INFO)
    fh = logging.FileHandler(log_file, encoding="utf-8")
    fh.setFormatter(logging.Formatter("%(asctime)s [%(levelname)s] %(message)s"))
    logger.addHandler(fh)
    logger.info(f"Initialized governed pipeline run '{run_id}' for dataset '{config.dataset_id}'.")

    stage_records: dict[str, StageExecutionRecord] = {}
    created_artifacts: dict[str, Path] = {}
    software_versions = probe_runtime_environment(config.r_binary_path)
    input_assets_manifest: list[dict[str, Any]] = []

    # 3. Record input asset checksum
    if config.input_path.is_file():
        inp_checksum = sha256_file(config.input_path)
        input_assets_manifest.append({
            "path": str(config.input_path),
            "sha256": inp_checksum,
            "size_bytes": config.input_path.stat().st_size,
        })
        logger.info(f"Verified input asset '{config.input_path}' (SHA-256: {inp_checksum[:12]}...).")
    else:
        logger.warning(f"Input path '{config.input_path}' is not a local regular file.")

    # 4. Quarantine DNT labels
    sanitized_metadata, quarantined_labels = _quarantine_dnt_labels(config.canonical_metadata)
    if quarantined_labels:
        logger.info(f"Quarantined {len(quarantined_labels)} DNT reference label records from feature generation.")

    # Align input asset source references with config.input_path if valid local file or directory
    if config.input_path.exists() and sanitized_metadata.get("input_data_assets"):
        for asset in sanitized_metadata["input_data_assets"]:
            src_ref = asset.get("source_file_identifier_or_reference")
            if isinstance(src_ref, dict):
                norm_val = src_ref.get("normalized_value")
                if not norm_val or not Path(str(norm_val)).exists():
                    src_ref["normalized_value"] = str(config.input_path)
                    src_ref["original_value"] = str(config.input_path)

    # Persist effective canonical metadata & checksum for all routes
    metadata_sha256: str | None = None
    if sanitized_metadata:
        meta_json_path = run_dir / "canonical_metadata.json"
        try:
            meta_json_path.write_text(json.dumps(sanitized_metadata, indent=2), encoding="utf-8")
            created_artifacts["canonical_metadata.json"] = meta_json_path
            metadata_sha256 = sha256_file(meta_json_path)
        except Exception as exc:
            logger.warning(f"Could not persist canonical_metadata.json: {exc}")

    # 5. Route Planning (Stage 1 / Format Detection)
    t0 = time.perf_counter()
    st1_start = datetime.now(timezone.utc).isoformat()
    route_plan = None
    if sanitized_metadata.get("input_data_assets"):
        route_plan = plan_route_execution(
            sanitized_metadata,
            enable_u3_deg_execution=config.enable_deg_execution,
            enable_u3_processed_execution=config.enable_processed_execution,
            enable_u4_single_cell_execution=config.enable_single_cell_execution,
        )
        effective_route = config.force_route or str(route_plan.route)
        plan_status = route_plan.status
    else:
        ext = config.input_path.suffix.lower()
        if ext in (".fastq", ".fq", ".gz") and ("_1" in config.input_path.name or "_2" in config.input_path.name):
            effective_route = config.force_route or str(Route.RAW_READ_PIPELINE)
            plan_status = "READY_FOR_EXECUTION"
        elif ext in (".xlsx", ".xls"):
            effective_route = config.force_route or str(Route.DIFFERENTIAL_EXPRESSION_PIPELINE)
            plan_status = "READY_FOR_EXECUTION"
        else:
            effective_route = config.force_route or str(Route.BULK_RAW_COUNT_PIPELINE)
            plan_status = "READY_FOR_BULK_COUNT_PIPELINE"

    st1_dur = time.perf_counter() - t0
    st1_end = datetime.now(timezone.utc).isoformat()

    logger.info(f"Route planning completed: {effective_route} (status: {plan_status}).")
    stage_records["stage_1_routing"] = StageExecutionRecord(
        stage_id="stage_1_routing",
        stage_name="Route Planning & Modality Detection",
        status=StageStatus.PASSED if (plan_status in ("READY_FOR_EXECUTION", "READY_FOR_BULK_COUNT_PIPELINE") or bool(config.force_route)) else StageStatus.BLOCKED,
        start_time_utc=st1_start,
        end_time_utc=st1_end,
        duration_seconds=st1_dur,
        metrics={"route": effective_route, "plan_status": plan_status},
    )

    # Halt if route planning is blocked (e.g. MANUAL_REVIEW) and not forced
    if stage_records["stage_1_routing"].status == StageStatus.BLOCKED and not config.force_route:
        logger.error(f"Route planning blocked: route '{effective_route}' requires manual review (status: {plan_status}).")
        return _finalize_run(
            run_id=run_id,
            dataset_id=config.dataset_id,
            route_name=effective_route,
            overall_status=StageStatus.BLOCKED,
            stage_records=stage_records,
            created_artifacts=created_artifacts,
            run_dir=run_dir,
            run_store=run_store,
            config=config,
            software_versions=software_versions,
            input_assets_manifest=input_assets_manifest,
            start_iso=start_iso,
            logger=logger,
            error_message=f"Route planning blocked: route '{effective_route}' requires manual review or is ineligible.",
        )

    # 6. Metadata Validation (Stages 3-4)
    t0 = time.perf_counter()
    st3_start = datetime.now(timezone.utc).isoformat()
    val = MetadataValidator()
    val_res = val.validate({k: v for k, v in sanitized_metadata.items() if k not in _ROUTING_EXECUTION_KEYS})
    st3_dur = time.perf_counter() - t0
    st3_end = datetime.now(timezone.utc).isoformat()

    is_meta_valid = str(val_res.status).upper() in ("VALID", "VALID_WITH_WARNINGS")
    meta_status = StageStatus.PASSED if is_meta_valid else StageStatus.FAILED
    meta_warnings = tuple(f.message for f in val_res.findings if f.severity.lower() == "warning")
    meta_errors = tuple(f.message for f in val_res.findings if f.severity.lower() == "error")

    stage_records["stage_3_metadata"] = StageExecutionRecord(
        stage_id="stage_3_metadata",
        stage_name="Metadata Validation & Schema Invariants",
        status=meta_status,
        start_time_utc=st3_start,
        end_time_utc=st3_end,
        duration_seconds=st3_dur,
        metrics={"is_valid": is_meta_valid, "findings_count": len(val_res.findings)},
        warnings=meta_warnings,
        errors=meta_errors,
    )
    logger.info(f"Metadata validation completed: {meta_status} ({len(val_res.findings)} findings).")

    # Halt if metadata schema is invalid (never bypass Stage 3 schema invariants via force_route)
    if not is_meta_valid:
        logger.error("Pipeline halting early due to invalid canonical metadata.")
        return _finalize_run(
            run_id=run_id,
            dataset_id=config.dataset_id,
            route_name=effective_route,
            overall_status=StageStatus.FAILED,
            stage_records=stage_records,
            created_artifacts=created_artifacts,
            run_dir=run_dir,
            run_store=run_store,
            config=config,
            software_versions=software_versions,
            input_assets_manifest=input_assets_manifest,
            start_iso=start_iso,
            logger=logger,
            error_message="Canonical metadata validation failed.",
        )

    # 6b. Deep Experimental Design Integrity Gate (Stage 3B)
    t0_int = time.perf_counter()
    st3b_start = datetime.now(timezone.utc).isoformat()
    int_checker = MetadataIntegrityChecker(min_biological_replicates=2)
    int_res = int_checker.check({k: v for k, v in sanitized_metadata.items() if k not in _ROUTING_EXECUTION_KEYS})
    st3b_dur = time.perf_counter() - t0_int
    st3b_end = datetime.now(timezone.utc).isoformat()
    int_warnings = tuple(f.message for f in int_res.findings if f.severity.lower() == "warning")
    int_errors = tuple(f.message for f in int_res.findings if f.severity.lower() == "error")
    stage_records["stage_3b_metadata_integrity"] = StageExecutionRecord(
        stage_id="stage_3b_metadata_integrity",
        stage_name="Experimental Design & Metadata Integrity",
        status=StageStatus.PASSED if int_res.is_valid else StageStatus.FAILED,
        start_time_utc=st3b_start,
        end_time_utc=st3b_end,
        duration_seconds=st3b_dur,
        metrics={"is_valid": int_res.is_valid, "findings_count": len(int_res.findings)},
        warnings=int_warnings,
        errors=int_errors,
    )
    if not int_res.is_valid:
        logger.error("Pipeline halting early due to Stage 3B experimental design integrity errors.")
        return _finalize_run(
            run_id=run_id,
            dataset_id=config.dataset_id,
            route_name=effective_route,
            overall_status=StageStatus.FAILED,
            stage_records=stage_records,
            created_artifacts=created_artifacts,
            run_dir=run_dir,
            run_store=run_store,
            config=config,
            software_versions=software_versions,
            input_assets_manifest=input_assets_manifest,
            start_iso=start_iso,
            logger=logger,
            error_message="Canonical metadata failed Stage 3B experimental design integrity check.",
        )

    # 7. Ingestion & Format Parsing (Stage 5)
    t0 = time.perf_counter()
    st5_start = datetime.now(timezone.utc).isoformat()
    raw_matrix: CountMatrix | None = None
    normalized: Any = None
    published_contrast_result: DifferentialExpressionContrastResult | None = None
    processed_dataset: Any = None
    is_raw_reads_input = False
    is_single_cell_route = False
    has_frac_counts = False
    single_cell_dispatch_res: Any = None
    effective_input_path = config.input_path

    try:
        if effective_route == str(Route.DIFFERENTIAL_EXPRESSION_PIPELINE) or config.input_path.suffix.lower() in (".xlsx", ".xls"):
            logger.info("Ingesting published differential expression table.")
            published_contrast_result, _ = ingest_published_deg_table(
                deg_table_path=config.input_path,
                metadata=sanitized_metadata,
            )
            st5_status = StageStatus.PASSED
        elif effective_route == str(Route.PROCESSED_EXPRESSION_PIPELINE):
            logger.info("Ingesting processed continuous expression matrix.")
            processed_dataset = ingest_processed_expression_matrix(
                matrix_path=config.input_path,
                metadata=sanitized_metadata,
            )
            st5_status = StageStatus.PASSED
        elif effective_route in (str(Route.SINGLE_CELL_COUNT_PIPELINE), str(Route.SINGLE_CELL_OBJECT_PIPELINE)):
            logger.info(f"Ingesting single-cell/single-nucleus asset via '{effective_route}'.")
            is_single_cell_route = True
            if config.enable_single_cell_execution and route_plan is not None and route_plan.status == "READY_FOR_EXECUTION":
                pb_out = run_dir / "pseudobulk_counts.tsv"
                single_cell_dispatch_res = dispatch_route_execution(route_plan, output_tsv_path=pb_out)
                if not single_cell_dispatch_res.is_success:
                    raise RuntimeError(single_cell_dispatch_res.error_message or "Single-cell pseudobulk execution failed.")
                raw_matrix = single_cell_dispatch_res.artifacts["count_matrix"]
                sanitized_metadata = single_cell_dispatch_res.artifacts["metadata"]
                if single_cell_dispatch_res.emitted_asset_path:
                    effective_input_path = Path(single_cell_dispatch_res.emitted_asset_path)
                    created_artifacts[effective_input_path.name] = effective_input_path
                st5_status = StageStatus.PASSED
            else:
                st5_status = StageStatus.BLOCKED
        elif effective_route == str(Route.RAW_READ_PIPELINE) and (
            config.input_path.name.endswith(".fastq")
            or config.input_path.name.endswith(".fastq.gz")
            or config.input_path.name.endswith(".fq.gz")
            or config.input_path.suffix.lower() == ".sra"
        ):
            logger.info(f"Ingesting raw reads asset '{config.input_path.name}' via RAW_READ_PIPELINE.")
            is_raw_reads_input = True
            st5_status = StageStatus.PASSED
        else:
            logger.info(f"Reading raw/estimated count matrix from '{config.input_path}'.")
            qc_rules = load_rules()
            declared_fmts = {
                str(a.get("input_data_format") or "").strip().lower()
                for a in sanitized_metadata.get("input_data_assets", [])
                if isinstance(a, dict)
            }
            detected_fmts = {
                str(getattr(r, "detected_format", "") or "").strip().lower()
                for r in (route_plan.routing_results if route_plan is not None else ())
            }
            allow_frac = bool(
                (declared_fmts & {"estimated_counts", "fractional_counts", "rsem_expected_counts", "salmon_numreads"})
                or ("estimated_counts" in detected_fmts)
            )
            raw_matrix, matrix_findings = read_matrix(config.input_path, qc_rules, allow_fractional_counts=allow_frac)
            if raw_matrix is None:
                errs = [f.message for f in matrix_findings if getattr(getattr(f, "severity", None), "value", str(getattr(f, "severity", ""))) == "ERROR"]
                if not errs:
                    errs = ["Matrix ingestion failed during Stage 5."]
                raise ValueError("; ".join(errs))
            st5_status = StageStatus.PASSED
    except Exception as exc:
        logger.error(f"Input ingestion failed: {exc}", exc_info=True)
        st5_status = StageStatus.FAILED
        stage_records["stage_5_ingestion"] = StageExecutionRecord(
            stage_id="stage_5_ingestion",
            stage_name="Input Parsing & Matrix Construction",
            status=StageStatus.FAILED,
            start_time_utc=st5_start,
            end_time_utc=datetime.now(timezone.utc).isoformat(),
            duration_seconds=time.perf_counter() - t0,
            errors=(str(exc),),
        )
        return _finalize_run(
            run_id=run_id,
            dataset_id=config.dataset_id,
            route_name=effective_route,
            overall_status=StageStatus.FAILED,
            stage_records=stage_records,
            created_artifacts=created_artifacts,
            run_dir=run_dir,
            run_store=run_store,
            config=config,
            software_versions=software_versions,
            input_assets_manifest=input_assets_manifest,
            start_iso=start_iso,
            logger=logger,
            error_message=f"Input ingestion failed: {exc}",
        )

    st5_dur = time.perf_counter() - t0
    st5_end = datetime.now(timezone.utc).isoformat()
    st5_metrics = {}
    if raw_matrix is not None:
        st5_metrics = {"genes_count": len(raw_matrix.gene_ids), "samples_count": len(raw_matrix.sample_ids), "sample_ids": list(raw_matrix.sample_ids)}
    elif processed_dataset is not None:
        st5_metrics = {
            "genes_count": processed_dataset.matrix.number_of_genes,
            "samples_count": processed_dataset.matrix.number_of_samples,
            "sample_ids": list(processed_dataset.matrix.sample_ids),
        }
    stage_records["stage_5_ingestion"] = StageExecutionRecord(
        stage_id="stage_5_ingestion",
        stage_name="Input Parsing & Matrix Construction",
        status=st5_status,
        start_time_utc=st5_start,
        end_time_utc=st5_end,
        duration_seconds=st5_dur,
        metrics=st5_metrics,
    )

    contrast_results_list: list[DifferentialExpressionContrastResult] = []
    blocked_contrast_results_list: list[DifferentialExpressionContrastResult] = []

    # 8. Route-Specific Execution Handlers
    if is_single_cell_route and raw_matrix is None:
        return _finalize_run(
            run_id=run_id,
            dataset_id=config.dataset_id,
            route_name=effective_route,
            overall_status=StageStatus.BLOCKED,
            stage_records=stage_records,
            created_artifacts=created_artifacts,
            run_dir=run_dir,
            run_store=run_store,
            config=config,
            software_versions=software_versions,
            input_assets_manifest=input_assets_manifest,
            start_iso=start_iso,
            logger=logger,
            error_message="Single-cell/single-nucleus route is disabled or not READY_FOR_EXECUTION (set enable_single_cell_execution=True).",
        )

    if is_raw_reads_input and config.enable_raw_read_execution and route_plan is not None and route_plan.status == "READY_FOR_EXECUTION":
        q_res = dispatch_route_execution(route_plan)
        qbridge_state = q_res.execution_state
        if q_res.is_success and ("count_matrix" in q_res.artifacts or q_res.emitted_asset_path is not None):
            if "count_matrix" in q_res.artifacts:
                raw_matrix = q_res.artifacts["count_matrix"]
            else:
                qc_rules = load_rules()
                raw_matrix, _ = read_matrix(Path(q_res.emitted_asset_path), qc_rules)
            if q_res.emitted_asset_path is not None:
                effective_input_path = Path(q_res.emitted_asset_path)
                created_artifacts[effective_input_path.name] = effective_input_path
            if "metadata" in q_res.artifacts:
                sanitized_metadata = q_res.artifacts["metadata"]
            is_raw_reads_input = False
    else:
        qbridge_state = "RAW_READ_ALIGNMENT_HANDOFF_REQUIRED"

    if processed_dataset is not None:
        # PROCESSED_EXPRESSION_PIPELINE: strictly block DESeq2 and mark raw-count QC NOT_APPLICABLE
        stage_records["stage_6a_qc"] = StageExecutionRecord(
            stage_id="stage_6a_qc",
            stage_name="Bulk Raw-Count QC",
            status=StageStatus.NOT_APPLICABLE,
            start_time_utc=st5_end,
            end_time_utc=st5_end,
            duration_seconds=0.0,
            metrics={"reason": "Processed continuous expression matrix ingested (TPM/FPKM); raw integer count QC not applicable."},
        )
        stage_records["stage_6b_harmonization"] = StageExecutionRecord(
            stage_id="stage_6b_harmonization",
            stage_name="Gene Harmonization (Ensembl 112)",
            status=StageStatus.PASSED,
            start_time_utc=st5_end,
            end_time_utc=st5_end,
            duration_seconds=0.0,
            metrics={"harmonized_genes": len(processed_dataset.harmonized_genes)},
        )
        stage_records["stage_6c_normalization"] = StageExecutionRecord(
            stage_id="stage_6c_normalization",
            stage_name="Cohort Normalization",
            status=StageStatus.NOT_APPLICABLE,
            start_time_utc=st5_end,
            end_time_utc=st5_end,
            duration_seconds=0.0,
            metrics={"reason": "Processed continuous expression matrix ingested; median-of-ratios count normalization not applicable."},
        )
        stage_records["stage_7a_contrasts"] = StageExecutionRecord(
            stage_id="stage_7a_contrasts",
            stage_name="Treatment-Control Contrast Pairing",
            status=StageStatus.PASSED if processed_dataset.is_statistically_eligible else StageStatus.BLOCKED,
            start_time_utc=st5_end,
            end_time_utc=st5_end,
            duration_seconds=0.0,
            metrics={"is_statistically_eligible": processed_dataset.is_statistically_eligible},
        )

        if config.enable_processed_execution and processed_dataset.is_u3_3_evaluable and processed_dataset.is_statistically_eligible:
            t0_de = time.perf_counter()
            st7b_start = datetime.now(timezone.utc).isoformat()
            if route_plan is not None and route_plan.executor_id == "processed_expression_pipeline_runner" and route_plan.status == "READY_FOR_EXECUTION":
                dispatch_res = dispatch_route_execution(route_plan, r_binary_path=config.r_binary_path)
                if not dispatch_res.is_success:
                    raise RuntimeError(dispatch_res.error_message or "Processed expression limma-trend execution failed.")
                de_dataset = dispatch_res.artifacts["differential_expression_dataset"]
            else:
                from src.differential_expression.limma_runner import run_limma_trend_pipeline
                de_dataset = run_limma_trend_pipeline(
                    dataset=processed_dataset,
                    metadata=sanitized_metadata,
                    r_binary_path=config.r_binary_path,
                    allow_python_fallback=False,
                )
            st7b_dur = time.perf_counter() - t0_de
            st7b_end = datetime.now(timezone.utc).isoformat()
            contrast_results_list.extend(de_dataset.eligible_results)
            blocked_contrast_results_list.extend(
                cr for cr in de_dataset.contrast_results if str(cr.status) != "ELIGIBLE"
            )
            if not contrast_results_list:
                raise RuntimeError("limma-trend produced zero eligible contrasts.")

            deseq2_csv_path = run_dir / "deseq2_results.csv"
            de_rows = []
            for cr in contrast_results_list:
                trt_sids = cr.treatment_sample_ids
                ctrl_sids = cr.control_sample_ids
                for g_res in cr.gene_results:
                    de_rows.append({
                        "contrast_id": cr.contrast_id,
                        "dataset_id": config.dataset_id,
                        "canonical_gene_id": g_res.canonical_gene_id,
                        "approved_symbol": g_res.approved_symbol,
                        "base_mean": g_res.base_mean,
                        "log2_fold_change": g_res.log2_fold_change,
                        "lfc_standard_error": g_res.lfc_standard_error,
                        "wald_statistic": g_res.wald_statistic,
                        "p_value": g_res.p_value,
                        "adjusted_p_value_bh": g_res.adjusted_p_value_bh,
                        "analysis_method": "limma_trend",
                        "test_statistic_type": "moderated_t",
                        "treatment_gsm_ids": ";".join(trt_sids),
                        "control_gsm_ids": ";".join(ctrl_sids),
                    })
            pd.DataFrame(de_rows).to_csv(deseq2_csv_path, index=False)
            created_artifacts["deseq2_results.csv"] = deseq2_csv_path

            sig_count = sum(
                1 for cr in contrast_results_list for g in cr.gene_results
                if g.adjusted_p_value_bh is not None and g.adjusted_p_value_bh < 0.05
            )
            total_eval = sum(len(cr.gene_results) for cr in contrast_results_list)
            stage_records["stage_7b_deseq2"] = StageExecutionRecord(
                stage_id="stage_7b_deseq2",
                stage_name="Differential Molecular Response (limma-trend)",
                status=StageStatus.PASSED,
                start_time_utc=st7b_start,
                end_time_utc=st7b_end,
                duration_seconds=st7b_dur,
                output_files=("deseq2_results.csv",),
                metrics={
                    "engine": "limma-trend",
                    "test_statistic": "moderated_t",
                    "evaluated_genes": total_eval,
                    "significant_degs_fdr05": sig_count,
                    "contrasts_count": len(contrast_results_list),
                    "design_formulas": sorted({str(getattr(cr, "design_formula", "") or "") for cr in contrast_results_list if getattr(cr, "design_formula", "")}),
                },
                warnings=("Continuous processed expression (TPM/FPKM) routed to limma-trend; DESeq2 strictly blocked.",),
            )
        else:
            stage_records["stage_7b_deseq2"] = StageExecutionRecord(
                stage_id="stage_7b_deseq2",
                stage_name="Differential Molecular Response (DESeq2)",
                status=StageStatus.BLOCKED,
                start_time_utc=st5_end,
                end_time_utc=st5_end,
                duration_seconds=0.0,
                metrics={
                    "reason": "BLOCKED_CONTINUOUS_EXPRESSION_ROUTING",
                    "blocked_engines": list(processed_dataset.blocked_analysis_engines),
                },
                warnings=("DESeq2 is strictly blocked for continuous normalized metrics (TPM/FPKM) to prevent invalid dispersion estimates.",),
            )
            for sid, sname in (
                ("stage_8a_cross_study", "Cross-Study Condition Registry"),
                ("stage_8b_coresponse", "Gene Co-Response & Network Modules"),
                ("stage_8c_pathway", "Pathway & Signaling GSEA"),
                ("stage_8d_evidence", "Compound-Gene-Pathway Evidence"),
            ):
                stage_records[sid] = StageExecutionRecord(
                    stage_id=sid,
                    stage_name=sname,
                    status=StageStatus.SKIPPED,
                    start_time_utc=st5_end,
                    end_time_utc=st5_end,
                    duration_seconds=0.0,
                )
            return _finalize_run(
                run_id=run_id,
                dataset_id=config.dataset_id,
                route_name=effective_route,
                overall_status=StageStatus.BLOCKED,
                stage_records=stage_records,
                created_artifacts=created_artifacts,
                run_dir=run_dir,
                run_store=run_store,
                config=config,
                software_versions=software_versions,
                input_assets_manifest=input_assets_manifest,
                start_iso=start_iso,
                logger=logger,
                error_message="DESeq2 is strictly blocked for continuous normalized metrics (TPM/FPKM); enable_processed_execution=True and n>=2 required for limma-trend.",
            )

    elif is_raw_reads_input:
        stage_records["stage_6a_qc"] = StageExecutionRecord(
            stage_id="stage_6a_qc",
            stage_name="Bulk Raw-Count QC",
            status=StageStatus.BLOCKED,
            start_time_utc=st5_end,
            end_time_utc=st5_end,
            duration_seconds=0.0,
            metrics={"reason": qbridge_state},
            warnings=("Raw reads (FASTQ/SRA) require alignment via quantification_bridge (STAR/featureCounts) before entering raw-count QC.",),
        )
        stage_records["stage_6b_harmonization"] = StageExecutionRecord(
            stage_id="stage_6b_harmonization",
            stage_name="Gene Harmonization (Ensembl 112)",
            status=StageStatus.SKIPPED,
            start_time_utc=st5_end,
            end_time_utc=st5_end,
            duration_seconds=0.0,
        )
        stage_records["stage_6c_normalization"] = StageExecutionRecord(
            stage_id="stage_6c_normalization",
            stage_name="Cohort Normalization",
            status=StageStatus.SKIPPED,
            start_time_utc=st5_end,
            end_time_utc=st5_end,
            duration_seconds=0.0,
        )
        stage_records["stage_7a_contrasts"] = StageExecutionRecord(
            stage_id="stage_7a_contrasts",
            stage_name="Treatment-Control Contrast Pairing",
            status=StageStatus.SKIPPED,
            start_time_utc=st5_end,
            end_time_utc=st5_end,
            duration_seconds=0.0,
        )
        stage_records["stage_7b_deseq2"] = StageExecutionRecord(
            stage_id="stage_7b_deseq2",
            stage_name="Differential Molecular Response (DESeq2)",
            status=StageStatus.SKIPPED,
            start_time_utc=st5_end,
            end_time_utc=st5_end,
            duration_seconds=0.0,
        )
        stage_records["stage_8a_cross_study"] = StageExecutionRecord(
            stage_id="stage_8a_cross_study",
            stage_name="Cross-Study Condition Registry",
            status=StageStatus.SKIPPED,
            start_time_utc=st5_end,
            end_time_utc=st5_end,
            duration_seconds=0.0,
        )
        stage_records["stage_8b_coresponse"] = StageExecutionRecord(
            stage_id="stage_8b_coresponse",
            stage_name="Gene Co-Response & Network Modules",
            status=StageStatus.SKIPPED,
            start_time_utc=st5_end,
            end_time_utc=st5_end,
            duration_seconds=0.0,
        )
        stage_records["stage_8c_pathway"] = StageExecutionRecord(
            stage_id="stage_8c_pathway",
            stage_name="Pathway & Signaling GSEA",
            status=StageStatus.SKIPPED,
            start_time_utc=st5_end,
            end_time_utc=st5_end,
            duration_seconds=0.0,
        )
        stage_records["stage_8d_evidence"] = StageExecutionRecord(
            stage_id="stage_8d_evidence",
            stage_name="Compound-Gene-Pathway Evidence",
            status=StageStatus.SKIPPED,
            start_time_utc=st5_end,
            end_time_utc=st5_end,
            duration_seconds=0.0,
        )
        return _finalize_run(
            run_id=run_id,
            dataset_id=config.dataset_id,
            route_name=effective_route,
            overall_status=StageStatus.BLOCKED,
            stage_records=stage_records,
            created_artifacts=created_artifacts,
            run_dir=run_dir,
            run_store=run_store,
            config=config,
            software_versions=software_versions,
            input_assets_manifest=input_assets_manifest,
            start_iso=start_iso,
            logger=logger,
            error_message="Raw reads (FASTQ/SRA) dispatched to quantification_bridge; alignment execution required before raw-count QC.",
        )

    elif published_contrast_result is not None:
        contrast_results_list.append(published_contrast_result)
        stage_records["stage_6a_qc"] = StageExecutionRecord(
            stage_id="stage_6a_qc",
            stage_name="Bulk Raw-Count QC",
            status=StageStatus.NOT_APPLICABLE,
            start_time_utc=st5_end,
            end_time_utc=st5_end,
            duration_seconds=0.0,
            metrics={"reason": "Published DEG table ingested; raw count QC not applicable."},
        )
        stage_records["stage_6b_harmonization"] = StageExecutionRecord(
            stage_id="stage_6b_harmonization",
            stage_name="Gene Harmonization (Ensembl 112)",
            status=StageStatus.PASSED,
            start_time_utc=st5_end,
            end_time_utc=st5_end,
            duration_seconds=0.0,
            metrics={"harmonized_genes": len(published_contrast_result.gene_results)},
        )
        stage_records["stage_6c_normalization"] = StageExecutionRecord(
            stage_id="stage_6c_normalization",
            stage_name="Cohort Normalization",
            status=StageStatus.NOT_APPLICABLE,
            start_time_utc=st5_end,
            end_time_utc=st5_end,
            duration_seconds=0.0,
            metrics={"reason": "Published DEG table ingested; size factor normalization not applicable."},
        )
        stage_records["stage_7a_contrasts"] = StageExecutionRecord(
            stage_id="stage_7a_contrasts",
            stage_name="Treatment-Control Contrast Pairing",
            status=StageStatus.PASSED,
            start_time_utc=st5_end,
            end_time_utc=st5_end,
            duration_seconds=0.0,
            metrics={"contrasts_count": 1, "contrast_id": published_contrast_result.contrast_id},
        )
        stage_records["stage_7b_deseq2"] = StageExecutionRecord(
            stage_id="stage_7b_deseq2",
            stage_name="Differential Molecular Response",
            status=StageStatus.PASSED,
            start_time_utc=st5_end,
            end_time_utc=st5_end,
            duration_seconds=0.0,
            output_files=("deseq2_results.csv",),
            metrics={"total_genes": len(published_contrast_result.gene_results)},
        )
        # Export published DEG results to deseq2_results.csv preserving GSM accessions
        deseq2_csv_path = run_dir / "deseq2_results.csv"
        de_rows = []
        trt_sids = published_contrast_result.treatment_sample_ids
        ctrl_sids = published_contrast_result.control_sample_ids
        pub_env = published_contrast_result.r_environment_info if isinstance(published_contrast_result.r_environment_info, dict) else {}
        pub_method = pub_env.get("analysis_method") or "published_unspecified"
        if pub_method == "unspecified":
            pub_method = "published_unspecified"
        pub_stat = pub_env.get("test_statistic_type") or "published_unspecified"
        if pub_stat == "unspecified":
            pub_stat = "published_unspecified"
        for g_res in published_contrast_result.gene_results:
            de_rows.append({
                "contrast_id": published_contrast_result.contrast_id,
                "dataset_id": config.dataset_id,
                "canonical_gene_id": g_res.canonical_gene_id,
                "approved_symbol": g_res.approved_symbol,
                "base_mean": g_res.base_mean,
                "log2_fold_change": g_res.log2_fold_change,
                "lfc_standard_error": g_res.lfc_standard_error,
                "wald_statistic": g_res.wald_statistic,
                "p_value": g_res.p_value,
                "adjusted_p_value_bh": g_res.adjusted_p_value_bh,
                "analysis_method": pub_method,
                "test_statistic_type": pub_stat,
                "treatment_gsm_ids": ";".join(trt_sids),
                "control_gsm_ids": ";".join(ctrl_sids),
            })
        pd.DataFrame(de_rows).to_csv(deseq2_csv_path, index=False)
        created_artifacts["deseq2_results.csv"] = deseq2_csv_path
    else:
        assert raw_matrix is not None
        # 9. Stage 6A: Quality Control
        t0 = time.perf_counter()
        st6a_start = datetime.now(timezone.utc).isoformat()
        asset_id = "asset_1"
        if sanitized_metadata.get("input_data_assets"):
            asset_id = sanitized_metadata["input_data_assets"][0].get("asset_id", "asset_1")
        assay_id = "assay_1"
        if sanitized_metadata.get("sequencing_assays"):
            assay_id = sanitized_metadata["sequencing_assays"][0].get("assay_id", "assay_1")

        has_frac_counts = any(
            isinstance(v, float) and not float(v).is_integer()
            for col in raw_matrix.columns
            for v in col
        )
        qc_result = validate_bulk_counts(
            path=effective_input_path,
            metadata=sanitized_metadata,
            asset_id=asset_id,
            assay_id=assay_id,
            allow_fractional_counts=has_frac_counts,
        )
        st6a_dur = time.perf_counter() - t0
        st6a_end = datetime.now(timezone.utc).isoformat()

        # Save QC report JSON
        qc_report_path = run_dir / "qc_report.json"
        qc_dict = asdict(qc_result)
        qc_report_path.write_text(json.dumps(qc_dict, indent=2, sort_keys=True, default=str), encoding="utf-8")
        created_artifacts["qc_report.json"] = qc_report_path

        qc_passed = qc_result.status in (QCStatus.PASS, QCStatus.PASS_WITH_WARNINGS)
        st6a_status = StageStatus.PASSED if qc_passed else StageStatus.FAILED
        stage_records["stage_6a_qc"] = StageExecutionRecord(
            stage_id="stage_6a_qc",
            stage_name="Bulk Raw-Count QC",
            status=st6a_status,
            start_time_utc=st6a_start,
            end_time_utc=st6a_end,
            duration_seconds=st6a_dur,
            output_files=("qc_report.json",),
            metrics={"qc_status": str(qc_result.status), "number_of_genes": qc_result.number_of_genes, "number_of_samples": qc_result.number_of_samples},
            warnings=tuple(f.message for f in qc_result.findings if f.severity.value == "WARNING"),
            errors=tuple(f.message for f in qc_result.findings if f.severity.value == "ERROR"),
        )
        logger.info(f"Stage 6A QC finished: {st6a_status}.")

        if not qc_passed:
            logger.error("Pipeline halting due to Stage 6A QC failure.")
            return _finalize_run(
                run_id=run_id,
                dataset_id=config.dataset_id,
                route_name=effective_route,
                overall_status=StageStatus.FAILED,
                stage_records=stage_records,
                created_artifacts=created_artifacts,
                run_dir=run_dir,
                run_store=run_store,
                config=config,
                software_versions=software_versions,
                input_assets_manifest=input_assets_manifest,
                start_iso=start_iso,
                logger=logger,
                error_message="Stage 6A Bulk Raw-Count QC failed.",
            )

        # 10. Stage 6B: Gene Harmonization (Ensembl 112)
        t0 = time.perf_counter()
        st6b_start = datetime.now(timezone.utc).isoformat()
        gene_ref = gene_reference or _get_cached_gene_reference()
        harmonized = harmonize_bulk_counts(
            matrix=raw_matrix,
            metadata=sanitized_metadata,
            asset_id=asset_id,
            assay_id=assay_id,
            qc_result=qc_result,
            reference=gene_ref,
        )
        st6b_dur = time.perf_counter() - t0
        st6b_end = datetime.now(timezone.utc).isoformat()

        stage_records["stage_6b_harmonization"] = StageExecutionRecord(
            stage_id="stage_6b_harmonization",
            stage_name="Gene Harmonization (Ensembl 112)",
            status=StageStatus.PASSED,
            start_time_utc=st6b_start,
            end_time_utc=st6b_end,
            duration_seconds=st6b_dur,
            metrics={
                "canonical_genes": harmonized.summary.uniquely_mapped_genes,
                "unmapped_genes": harmonized.summary.unmapped_genes,
                "total_genes": harmonized.summary.total_genes,
            },
        )
        logger.info(f"Stage 6B Gene Harmonization finished: {harmonized.summary.uniquely_mapped_genes} canonical genes.")

        # 11. Stage 6C: Normalization
        t0 = time.perf_counter()
        st6c_start = datetime.now(timezone.utc).isoformat()
        normalized = normalize_bulk_dataset(
            harmonized,
            sanitized_metadata,
            collision_disposition=config.collision_disposition,
        )
        st6c_dur = time.perf_counter() - t0
        st6c_end = datetime.now(timezone.utc).isoformat()

        all_size_factors = {
            sf.sample_id: sf.size_factor
            for cr in normalized.cohort_results
            for sf in cr.size_factors
        }
        stage_records["stage_6c_normalization"] = StageExecutionRecord(
            stage_id="stage_6c_normalization",
            stage_name="Cohort Normalization (DESeq2 Size Factors)",
            status=StageStatus.PASSED,
            start_time_utc=st6c_start,
            end_time_utc=st6c_end,
            duration_seconds=st6c_dur,
            metrics={"size_factors": all_size_factors, "number_of_cohorts": len(normalized.cohort_results)},
        )
        logger.info(f"Stage 6C Normalization finished: {len(all_size_factors)} samples normalized.")

        # 12. Stage 7A: Treatment-Control Contrast Construction
        t0 = time.perf_counter()
        st7a_start = datetime.now(timezone.utc).isoformat()
        contrast_dataset = build_response_contrasts(normalized, sanitized_metadata)
        st7a_dur = time.perf_counter() - t0
        st7a_end = datetime.now(timezone.utc).isoformat()

        eligible_contrasts = [c for c in contrast_dataset.contrasts if c.status == ContrastStatus.ELIGIBLE]
        st7a_status = StageStatus.PASSED if eligible_contrasts else StageStatus.BLOCKED
        st7a_warnings = tuple(f.message for c in contrast_dataset.contrasts for f in c.findings if f.severity.lower() == "warning")
        st7a_errors = tuple(f.message for c in contrast_dataset.contrasts for f in c.findings if f.severity.lower() == "error")

        stage_records["stage_7a_contrasts"] = StageExecutionRecord(
            stage_id="stage_7a_contrasts",
            stage_name="Treatment-Control Contrast Pairing",
            status=st7a_status,
            start_time_utc=st7a_start,
            end_time_utc=st7a_end,
            duration_seconds=st7a_dur,
            metrics={
                "total_contrasts": len(contrast_dataset.contrasts),
                "eligible_contrasts": len(eligible_contrasts),
            },
            warnings=st7a_warnings,
            errors=st7a_errors,
        )
        logger.info(f"Stage 7A Contrast Pairing finished: {len(eligible_contrasts)} eligible contrasts.")

        # Check Biological Replication Guard (n >= 2): isolate blocked contrasts while allowing eligible contrasts
        if not eligible_contrasts:
            logger.warning(
                "Biological replication guard active: contrast(s) lack >= 2 independent biological replicates. "
                "Halting inferential DESeq2 to prevent ungrounded claims."
            )
            stage_records["stage_7b_deseq2"] = StageExecutionRecord(
                stage_id="stage_7b_deseq2",
                stage_name="Differential Molecular Response (DESeq2)",
                status=StageStatus.BLOCKED,
                start_time_utc=st7a_end,
                end_time_utc=st7a_end,
                duration_seconds=0.0,
                metrics={"reason": "BLOCKED_INSUFFICIENT_BIOLOGICAL_REPLICATION"},
                warnings=("Biological replication guard: minimum n >= 2 required for inferential differential expression.",),
            )
            stage_records["stage_8a_cross_study"] = StageExecutionRecord(
                stage_id="stage_8a_cross_study",
                stage_name="Cross-Study Condition Registry",
                status=StageStatus.SKIPPED,
                start_time_utc=st7a_end,
                end_time_utc=st7a_end,
                duration_seconds=0.0,
            )
            stage_records["stage_8b_coresponse"] = StageExecutionRecord(
                stage_id="stage_8b_coresponse",
                stage_name="Gene Co-Response & Networks",
                status=StageStatus.SKIPPED,
                start_time_utc=st7a_end,
                end_time_utc=st7a_end,
                duration_seconds=0.0,
            )
            stage_records["stage_8c_pathway"] = StageExecutionRecord(
                stage_id="stage_8c_pathway",
                stage_name="Pathway & Signaling GSEA",
                status=StageStatus.SKIPPED,
                start_time_utc=st7a_end,
                end_time_utc=st7a_end,
                duration_seconds=0.0,
            )
            stage_records["stage_8d_evidence"] = StageExecutionRecord(
                stage_id="stage_8d_evidence",
                stage_name="Compound-Gene-Pathway Evidence",
                status=StageStatus.SKIPPED,
                start_time_utc=st7a_end,
                end_time_utc=st7a_end,
                duration_seconds=0.0,
            )
            return _finalize_run(
                run_id=run_id,
                dataset_id=config.dataset_id,
                route_name=effective_route,
                overall_status=StageStatus.BLOCKED,
                stage_records=stage_records,
                created_artifacts=created_artifacts,
                run_dir=run_dir,
                run_store=run_store,
                config=config,
                software_versions=software_versions,
                input_assets_manifest=input_assets_manifest,
                start_iso=start_iso,
                logger=logger,
                error_message="Inferential analysis gated by biological replication requirement (n >= 2).",
            )

        # 13. Stage 7B: DESeq2 Differential Expression
        t0 = time.perf_counter()
        st7b_start = datetime.now(timezone.utc).isoformat()
        if mock_deseq2_runner is not None:
            logger.info("Invoking mock DESeq2 runner for testing.")
            de_dataset = mock_deseq2_runner(contrast_dataset)
        else:
            from src.differential_expression.method_selector import (
                InputScale,
                StatisticalMethodChoice,
                assess_replication_and_design,
                select_statistical_method,
                verify_matrix_numeric_provenance,
            )
            hmat = harmonized.matrix
            mat_df = pd.DataFrame(dict(zip(hmat.sample_ids, hmat.columns)), index=hmat.gene_ids) if hmat is not None else pd.DataFrame()
            pprov = sanitized_metadata.get("processing_provenance", {}) or {}
            quant_tool = str(pprov.get("software_pipeline") or pprov.get("quantification_method") or "")
            _pprov_scale = str(pprov.get("expression_scale") or pprov.get("matrix_value_type") or "").strip().lower()
            _norm_status = str(pprov.get("normalization_status") or "").strip().lower()
            if pprov.get("is_log_transformed") is True or "log" in _pprov_scale or any(k in _pprov_scale for k in ("tpm", "fpkm", "rpkm")):
                declared_scale = InputScale.NORMALIZED_CONTINUOUS
            elif _norm_status and "unnormalized" not in _norm_status and any(k in _norm_status for k in ("deseq2", "tmm", "normalized", "vst", "rlog")):
                declared_scale = InputScale.NORMALIZED_CONTINUOUS
            elif "normalized" in _pprov_scale and "unnormalized" not in _pprov_scale:
                declared_scale = InputScale.NORMALIZED_CONTINUOUS
            elif any(k in _pprov_scale for k in ("fractional", "estimated")) or any(t in quant_tool.lower() for t in ("salmon", "rsem", "kallisto")):
                declared_scale = InputScale.FRACTIONAL_ESTIMATED_COUNTS
            elif any(k in _pprov_scale for k in ("raw", "integer", "unnormalized")) or "unnormalized" in _norm_status or any(t in quant_tool.lower() for t in ("featurecounts", "htseq", "star")):
                declared_scale = InputScale.RAW_INTEGER_COUNTS
            else:
                declared_scale = InputScale.UNKNOWN
            prov_audit = verify_matrix_numeric_provenance(
                mat_df,
                declared_scale=declared_scale,
                is_log_transformed=pprov.get("is_log_transformed"),
            )
            rep_audit = assess_replication_and_design(sanitized_metadata, design_formula=config.design_formula or "~ condition")
            method_dec = select_statistical_method(prov_audit, rep_audit, quantification_tool=quant_tool)

            if method_dec.selected_method == StatisticalMethodChoice.BLOCKED_NEEDS_USER_INPUT or not method_dec.is_training_eligible:
                st7b_dur = time.perf_counter() - t0
                st7b_end = datetime.now(timezone.utc).isoformat()
                stage_records["stage_7b_deseq2"] = StageExecutionRecord(
                    stage_id="stage_7b_deseq2",
                    stage_name="Differential Molecular Response",
                    status=StageStatus.BLOCKED,
                    start_time_utc=st7b_start,
                    end_time_utc=st7b_end,
                    duration_seconds=st7b_dur,
                    metrics={
                        "reason": method_dec.rationale,
                        "is_exploratory_only": method_dec.is_exploratory_only,
                        "missing_metadata_requests": list(method_dec.missing_metadata_requests),
                    },
                    warnings=(method_dec.user_facing_explanation,),
                )
                return _finalize_run(
                    run_id=run_id,
                    dataset_id=config.dataset_id,
                    route_name=effective_route,
                    overall_status=StageStatus.BLOCKED,
                    stage_records=stage_records,
                    created_artifacts=created_artifacts,
                    run_dir=run_dir,
                    run_store=run_store,
                    config=config,
                    software_versions=software_versions,
                    input_assets_manifest=input_assets_manifest,
                    start_iso=start_iso,
                    logger=logger,
                    error_message=method_dec.user_facing_explanation,
                )

            if method_dec.selected_method == StatisticalMethodChoice.EDGER_TMM_QLF:
                logger.info(f"MethodSelector selected edgeR-TMM ({method_dec.rationale}).")
                from src.differential_expression.limma_voom_runner import run_edger_tmm_pipeline
                de_dataset = run_edger_tmm_pipeline(
                    contrast_dataset=contrast_dataset,
                    harmonized_dataset=harmonized,
                    sample_metadata=sanitized_metadata.get("samples", []),
                    r_binary_path=config.r_binary_path,
                    timeout_seconds=config.timeout_seconds,
                )
            elif method_dec.selected_method == StatisticalMethodChoice.LIMMA_VOOM_MOR_V1:
                logger.info(f"MethodSelector selected limma-voom ({method_dec.rationale}).")
                from src.differential_expression.limma_voom_runner import run_limma_voom_pipeline
                de_dataset = run_limma_voom_pipeline(
                    contrast_dataset=contrast_dataset,
                    harmonized_dataset=harmonized,
                    sample_metadata=sanitized_metadata.get("samples", []),
                    r_binary_path=config.r_binary_path,
                    timeout_seconds=config.timeout_seconds,
                )
            else:
                logger.info(f"MethodSelector selected DESeq2 ({method_dec.rationale}).")
                de_dataset = run_differential_expression(
                    contrast_dataset=contrast_dataset,
                    normalized_dataset=normalized,
                    harmonized_dataset=harmonized,
                    sample_metadata=sanitized_metadata.get("samples", []),
                    r_binary_path=config.r_binary_path,
                    strict_version_check=True,
                    r_timeout_seconds=config.timeout_seconds,
                )
        st7b_dur = time.perf_counter() - t0
        st7b_end = datetime.now(timezone.utc).isoformat()

        eligible_cid_set = {c.contrast_id for c in eligible_contrasts}
        all_de_contrasts = list(getattr(de_dataset, "contrast_results", ()))
        contrast_results_list.extend(
            cr for cr in all_de_contrasts
            if cr.contrast_id in eligible_cid_set and str(getattr(cr, "status", "ELIGIBLE")) == "ELIGIBLE"
        )
        blocked_contrast_results_list.extend(
            cr for cr in all_de_contrasts
            if cr.contrast_id not in eligible_cid_set or str(getattr(cr, "status", "ELIGIBLE")) != "ELIGIBLE"
        )
        if not contrast_results_list:
            raise RuntimeError("DESeq2 produced zero eligible contrasts.")
        primary_cr = contrast_results_list[0]

        # Export Stage 7B DESeq2 CSV preserving GSM identifiers across all evaluated contrasts
        deseq2_csv_path = run_dir / "deseq2_results.csv"
        de_rows = []
        for cr in contrast_results_list:
            gene_res_list = cr.gene_results if hasattr(cr, "gene_results") else getattr(cr, "results", ())
            trt_sids = cr.treatment_sample_ids if hasattr(cr, "treatment_sample_ids") else getattr(cr.contrast, "treatment_sample_ids", ())
            ctrl_sids = cr.control_sample_ids if hasattr(cr, "control_sample_ids") else getattr(cr.contrast, "control_sample_ids", ())

            _de_ver = getattr(cr, "de_version", "")
            _is_edger = _de_ver == "edger_tmm_qlf"
            _is_voom = _de_ver == "limma_voom_mor_v1" or (has_frac_counts and not _is_edger)
            _cr_method = getattr(cr, "analysis_method", None) or (
                "edger_tmm_qlf" if _is_edger else ("limma_voom_median_of_ratios" if _is_voom else "deseq2_wald")
            )
            _cr_stat_type = getattr(cr, "test_statistic_type", None) or (
                "signed_sqrt_quasi_likelihood_f" if _is_edger else ("moderated_t" if _is_voom else "wald")
            )
            for g_res in gene_res_list:
                de_rows.append({
                    "contrast_id": cr.contrast_id,
                    "dataset_id": config.dataset_id,
                    "canonical_gene_id": g_res.canonical_gene_id,
                    "approved_symbol": g_res.approved_symbol,
                    "base_mean": g_res.base_mean,
                    "log2_fold_change": g_res.log2_fold_change,
                    "lfc_standard_error": g_res.lfc_standard_error,
                    "wald_statistic": g_res.wald_statistic,
                    "original_test_statistic": getattr(g_res, "original_test_statistic", None),
                    "p_value": g_res.p_value,
                    "adjusted_p_value_bh": g_res.adjusted_p_value_bh,
                    "analysis_method": _cr_method,
                    "test_statistic_type": getattr(g_res, "test_statistic_type", None) or _cr_stat_type,
                    "treatment_gsm_ids": ";".join(trt_sids),
                    "control_gsm_ids": ";".join(ctrl_sids),
                })
        pd.DataFrame(de_rows).to_csv(deseq2_csv_path, index=False)
        created_artifacts["deseq2_results.csv"] = deseq2_csv_path

        # Export excluded genes audit across all evaluated contrasts
        ex_csv_path = run_dir / "excluded_genes_audit.csv"
        ex_rows = []
        for cr in contrast_results_list:
            for eg in cr.excluded_genes:
                ex_rows.append({
                    "contrast_id": cr.contrast_id,
                    "original_gene_id": getattr(eg, "original_gene_id", getattr(eg, "canonical_gene_id", "")),
                    "canonical_gene_id": getattr(eg, "canonical_gene_id", ""),
                    "exclusion_reason": eg.exclusion_reason.value if hasattr(eg.exclusion_reason, "value") else str(eg.exclusion_reason),
                    "mapping_status": getattr(eg, "mapping_status", ""),
                    "details": getattr(eg, "details", ""),
                })
        pd.DataFrame(ex_rows).to_csv(ex_csv_path, index=False)
        created_artifacts["excluded_genes_audit.csv"] = ex_csv_path

        sig_count = sum(
            1 for cr in contrast_results_list
            for g in (cr.gene_results if hasattr(cr, "gene_results") else getattr(cr, "results", ()))
            if g.adjusted_p_value_bh is not None and g.adjusted_p_value_bh < 0.05
        )
        total_eval = sum(len(cr.gene_results if hasattr(cr, "gene_results") else getattr(cr, "results", ())) for cr in contrast_results_list)
        total_excl = sum(len(cr.excluded_genes) for cr in contrast_results_list)
        stage_records["stage_7b_deseq2"] = StageExecutionRecord(
            stage_id="stage_7b_deseq2",
            stage_name="Differential Molecular Response (DESeq2)",
            status=StageStatus.PASSED,
            start_time_utc=st7b_start,
            end_time_utc=st7b_end,
            duration_seconds=st7b_dur,
            output_files=("deseq2_results.csv", "excluded_genes_audit.csv", "statistical_design_evidence.json"),
            metrics={
                "evaluated_genes": total_eval,
                "excluded_genes": total_excl,
                "significant_degs_fdr05": sig_count,
                "contrasts_count": len(contrast_results_list),
                "design_formulas": sorted({str(getattr(cr, "design_formula", "") or "") for cr in contrast_results_list if getattr(cr, "design_formula", "")}),
            },
        )
        logger.info(f"Stage 7B DESeq2 finished: {sig_count} significant DEGs (FDR < 0.05).")

    # Persist per-comparison statistical design formulas, sample-level design matrices, covariates, and execution evidence
    if contrast_results_list:
        def _meta_val(obj: Any) -> str | None:
            if isinstance(obj, dict):
                v = obj.get("normalized_value") if obj.get("normalized_value") is not None else obj.get("original_value")
                return str(v).strip() if v is not None and str(v).strip() else None
            return str(obj).strip() if obj is not None and str(obj).strip() else None

        _sample_meta_by_id = {
            s["sample_id"]: s
            for s in sanitized_metadata.get("samples", [])
            if isinstance(s, dict) and s.get("sample_id")
        }
        def _build_design_record(_cr: Any) -> dict[str, Any]:
            _formula = str(getattr(_cr, "design_formula", "") or "")
            _covs = [
                cov for cov in ("biological_source", "batch")
                if cov in _formula
            ]
            _t_sids = tuple(getattr(_cr, "treatment_sample_ids", ()) or ())
            _c_sids = tuple(getattr(_cr, "control_sample_ids", ()) or ())
            _design_matrix: list[dict[str, Any]] = []
            for _arm, _sids in (("control", _c_sids), ("treatment", _t_sids)):
                for _sid in _sids:
                    _sm = _sample_meta_by_id.get(_sid, {})
                    _batch_val = None
                    for _bk in ("experimental_batch_id", "batch_id", "sequencing_batch_id", "processing_batch_id", "library_prep_batch_id"):
                        _bv = _meta_val(_sm.get(_bk))
                        if _bv:
                            _batch_val = _bv
                            break
                    _design_matrix.append({
                        "sample_id": _sid,
                        "condition": _arm,
                        "biological_replicate_id": _meta_val(_sm.get("biological_replicate_id")),
                        "biological_source_id": _meta_val(_sm.get("biological_source_id")),
                        "batch_id": _batch_val,
                        "organoid_context_id": _meta_val(_sm.get("organoid_context_id")),
                        "collection_age": _meta_val(_sm.get("developmental_age_or_stage_at_collection")),
                    })
            return {
                "contrast_id": _cr.contrast_id,
                "relationship_id": getattr(_cr, "relationship_id", None),
                "status": str(getattr(_cr, "status", "ELIGIBLE")),
                "analysis_method": getattr(_cr, "analysis_method", None) or ("limma_trend" if effective_route == "PROCESSED_EXPRESSION_PIPELINE" else (getattr(_cr, "de_version", "") if getattr(_cr, "de_version", "") in ("edger_tmm_qlf", "limma_voom_mor_v1") else ("limma_voom_median_of_ratios" if has_frac_counts else "deseq2_wald"))),
                "test_statistic_type": getattr(_cr, "test_statistic_type", None) or ("signed_sqrt_quasi_likelihood_f" if getattr(_cr, "de_version", "") == "edger_tmm_qlf" else ("moderated_t" if (effective_route == "PROCESSED_EXPRESSION_PIPELINE" or getattr(_cr, "de_version", "") == "limma_voom_mor_v1" or has_frac_counts) else "wald")),
                "original_test_statistic_type": "quasi_likelihood_f" if getattr(_cr, "de_version", "") == "edger_tmm_qlf" else None,
                "design_formula": _formula,
                "design_rationale": getattr(_cr, "design_rationale", ""),
                "covariates_included": _covs,
                "treatment_sample_ids": list(_t_sids),
                "control_sample_ids": list(_c_sids),
                "treatment_biological_replicate_ids": list(getattr(_cr, "treatment_biological_replicate_ids", ()) or ()),
                "control_biological_replicate_ids": list(getattr(_cr, "control_biological_replicate_ids", ()) or ()),
                "biological_source_ids": list(getattr(_cr, "biological_source_ids", ()) or ()),
                "organoid_context_ids": list(getattr(_cr, "organoid_context_ids", ()) or ()),
                "sample_design_matrix": _design_matrix,
            }

        _design_records = [_build_design_record(_cr) for _cr in contrast_results_list]
        _blocked_design_records = [_build_design_record(_cr) for _cr in blocked_contrast_results_list]

        _design_evidence_payload = {
            "run_id": run_id,
            "dataset_id": config.dataset_id,
            "route_name": effective_route,
            "git_commit_sha": software_versions.get("git_commit_sha", "unknown"),
            "metadata_sha256": metadata_sha256,
            "software_versions": software_versions,
            "contrasts": _design_records,
            "blocked_contrasts": _blocked_design_records,
        }
        _design_ev_path = run_dir / "statistical_design_evidence.json"
        _design_ev_path.write_text(json.dumps(_design_evidence_payload, indent=2), encoding="utf-8")
        created_artifacts["statistical_design_evidence.json"] = _design_ev_path

    # 14. Stage 8A: Cross-Study Condition Registry
    registry: ConditionGeneResponseRegistry | None = None
    if config.enable_stage8a and contrast_results_list:
        t0 = time.perf_counter()
        st8a_start = datetime.now(timezone.utc).isoformat()

        # Build contrast-level biological & model metadata map from canonical metadata
        def _val_str(obj: Any) -> str | None:
            if isinstance(obj, dict):
                v = obj.get("normalized_value") if obj.get("normalized_value") is not None else obj.get("original_value")
                return str(v) if v is not None and str(v).strip() else None
            return str(obj) if obj is not None and str(obj).strip() else None

        _bios_map = {b.get("biological_source_id"): b for b in sanitized_metadata.get("biological_sources", [])}
        _orgs_map = {o.get("organoid_context_id"): o for o in sanitized_metadata.get("organoid_contexts", [])}
        _cmeta_map: dict[str, dict[str, Any]] = {}
        for _cr in contrast_results_list:
            _b_ids = getattr(_cr, "biological_source_ids", ()) or ()
            _o_ids = getattr(_cr, "organoid_context_ids", ()) or ()
            _ctypes = sorted({x for x in (_val_str(_bios_map.get(bid, {}).get("cell_type") or _bios_map.get(bid, {}).get("source_material_type")) for bid in _b_ids) if x})
            _donors = sorted({x for x in (_val_str(_bios_map.get(bid, {}).get("donor_id") or _bios_map.get(bid, {}).get("donor_identifier")) for bid in _b_ids) if x})
            _lines = sorted({x for x in (_val_str(_bios_map.get(bid, {}).get("cell_line") or _bios_map.get(bid, {}).get("cell_line_or_source_identifier")) for bid in _b_ids) if x})
            _models = sorted({x for x in (_val_str(_orgs_map.get(oid, {}).get("organoid_type")) for oid in _o_ids) if x})
            _cmeta_map[_cr.contrast_id] = {
                "cell_type": "; ".join(_ctypes) if _ctypes else None,
                "donor_id": "; ".join(_donors) if _donors else None,
                "cell_line": "; ".join(_lines) if _lines else None,
                "model_type": "; ".join(_models) if _models else (_o_ids[0] if _o_ids else None),
            }

        registry = build_condition_gene_response_registry(
            contrast_results_list,
            contrast_metadata_map=_cmeta_map,
        )
        reg_qc = audit_registry_qc(
            registry,
            contrast_results_list,
            canonical_metadata=sanitized_metadata,
            contrast_metadata_map=_cmeta_map,
        )
        reg_csv_path = run_dir / "condition_gene_response_registry.csv"
        export_registry_to_csv(registry, reg_csv_path)
        created_artifacts["condition_gene_response_registry.csv"] = reg_csv_path

        st8a_dur = time.perf_counter() - t0
        st8a_end = datetime.now(timezone.utc).isoformat()
        stage_records["stage_8a_cross_study"] = StageExecutionRecord(
            stage_id="stage_8a_cross_study",
            stage_name="Cross-Study Condition Registry",
            status=StageStatus.PASSED if reg_qc.is_valid else StageStatus.FAILED,
            start_time_utc=st8a_start,
            end_time_utc=st8a_end,
            duration_seconds=st8a_dur,
            output_files=("condition_gene_response_registry.csv",),
            metrics={"total_records": len(registry.records), "is_qc_valid": reg_qc.is_valid},
            errors=reg_qc.findings if not reg_qc.is_valid else (),
        )
        if not reg_qc.is_valid:
            logger.error("Stage 8A QC failed; blocking downstream Stage 8D consumption of invalid registry records.")
            registry = None
        else:
            logger.info(f"Stage 8A Condition Registry created: {len(registry.records)} gene records.")
    else:
        stage_records["stage_8a_cross_study"] = StageExecutionRecord(
            stage_id="stage_8a_cross_study",
            stage_name="Cross-Study Condition Registry",
            status=StageStatus.SKIPPED,
            start_time_utc=datetime.now(timezone.utc).isoformat(),
            end_time_utc=datetime.now(timezone.utc).isoformat(),
            duration_seconds=0.0,
        )

    # 15. Stage 8B: Gene Co-Response & Networks
    # Invariant: Respect data eligibility requirements.
    # A single contrast (or single study) cannot infer empirical data-adaptive co-response modules.
    network_summary: Any = None
    if config.enable_stage8b and getattr(config, "frozen_coresponse_network", None) is not None:
        t0 = time.perf_counter()
        st8b_start = datetime.now(timezone.utc).isoformat()
        from src.features.coresponse.runner import apply_frozen_coresponse_network
        resp_genes = sorted({
            r.canonical_ensembl_gene_id
            for r in (registry.records if registry is not None else ())
            if r.adjusted_p_value is not None and r.adjusted_p_value < 0.05
        })
        frozen_res = apply_frozen_coresponse_network(
            frozen_network=config.frozen_coresponse_network,
            responsive_genes=resp_genes,
            output_topology_csv=run_dir / "stage8b_frozen_projected_topology.csv",
        )
        if (run_dir / "stage8b_frozen_projected_topology.csv").exists():
            created_artifacts["stage8b_frozen_projected_topology.csv"] = run_dir / "stage8b_frozen_projected_topology.csv"
        stage_records["stage_8b_coresponse"] = StageExecutionRecord(
            stage_id="stage_8b_coresponse",
            stage_name="Gene Co-Response & Network Modules",
            status=StageStatus.PASSED,
            start_time_utc=st8b_start,
            end_time_utc=datetime.now(timezone.utc).isoformat(),
            duration_seconds=time.perf_counter() - t0,
            output_files=("stage8b_frozen_projected_topology.csv",) if (run_dir / "stage8b_frozen_projected_topology.csv").exists() else (),
            metrics=frozen_res,
        )
    elif config.enable_stage8b:
        t0 = time.perf_counter()
        st8b_start = datetime.now(timezone.utc).isoformat()

        # Check multi-contrast eligibility
        if len(contrast_results_list) < 2:
            st8b_dur = time.perf_counter() - t0
            st8b_end = datetime.now(timezone.utc).isoformat()
            stage_records["stage_8b_coresponse"] = StageExecutionRecord(
                stage_id="stage_8b_coresponse",
                stage_name="Gene Co-Response & Network Modules",
                status=StageStatus.BLOCKED,
                start_time_utc=st8b_start,
                end_time_utc=st8b_end,
                duration_seconds=st8b_dur,
                metrics={
                    "eligibility": "BLOCKED_INSUFFICIENT_CONTRASTS",
                    "reason": "Empirical data-adaptive co-response network learning requires multiple independent contrasts across varied conditions.",
                },
                warnings=("Stage 8B co-response network learning blocked for single-contrast dataset.",),
            )
            logger.info("Stage 8B co-response network learning blocked: dataset has only 1 contrast.")
        else:
            # Multi-contrast co-response analysis
            try:
                import numpy as np
                from src.features.coresponse.models import PartitionAssignment
                from src.features.coresponse.partitioning import verify_partition_isolation

                # Build continuous, log-stabilized expression matrix across all applicable routes
                expr_scale_note = "none"
                if processed_dataset is not None and getattr(processed_dataset, "matrix", None) is not None:
                    pmat = processed_dataset.matrix
                    expr_df = pd.DataFrame(dict(zip(pmat.sample_ids, pmat.columns)), index=pmat.gene_ids)
                    if not getattr(processed_dataset.provenance, "is_log_transformed", True):
                        expr_df = np.log2(expr_df + 1.0)
                        expr_scale_note = "processed_linear_to_log2p1"
                    else:
                        expr_scale_note = "processed_already_log_transformed"
                elif normalized is not None and getattr(normalized, "cohort_results", None):
                    cohort_dfs = [
                        pd.DataFrame(
                            dict(zip(cr.diagnostic_normalized_matrix.sample_ids, cr.diagnostic_normalized_matrix.columns)),
                            index=cr.diagnostic_normalized_matrix.gene_ids,
                        )
                        for cr in normalized.cohort_results
                        if getattr(cr, "diagnostic_normalized_matrix", None) is not None
                    ]
                    if cohort_dfs:
                        norm_df = pd.concat(cohort_dfs, axis=1)
                        norm_df = norm_df.loc[:, ~norm_df.columns.duplicated()]
                        expr_df = np.log2(norm_df + 1.0)
                        expr_scale_note = "deseq2_size_factor_normalized_log2p1"
                    else:
                        expr_df = pd.DataFrame()
                else:
                    expr_df = pd.DataFrame()
                    expr_scale_note = "no_sample_level_expression_matrix"

                # Build sample metadata DataFrame to guard against Simpson's paradox and multi-condition confounding
                sample_meta_rows = sanitized_metadata.get("samples", [])
                sample_meta_df = pd.DataFrame(sample_meta_rows).set_index("sample_id") if sample_meta_rows else None

                # Enforce training-partition isolation (canonical IDs, mixtures, shared controls, study families)
                if (
                    config.training_chemical_ids is not None
                    or config.held_out_chemical_ids is not None
                    or config.training_study_family_ids is not None
                    or config.held_out_study_family_ids is not None
                ) and not expr_df.empty:
                    train_chems = {c.strip().lower() for c in (config.training_chemical_ids or ()) if c.strip()}
                    held_chems = {c.strip().lower() for c in (config.held_out_chemical_ids or ()) if c.strip()}
                    train_fams = {f.strip().lower() for f in (config.training_study_family_ids or ()) if f.strip()}
                    held_fams = {f.strip().lower() for f in (config.held_out_study_family_ids or ()) if f.strip()}
                    study_fam_l = str(sanitized_metadata.get("study", {}).get("study_family_id") or config.dataset_id).strip().lower()
                    if (held_fams and study_fam_l in held_fams) or (train_fams and study_fam_l not in train_fams):
                        expr_df = expr_df.iloc[:, 0:0]
                    else:
                        cond_chems: dict[str, set[str]] = {}
                        for exp in sanitized_metadata.get("exposures", []):
                            cid = exp.get("condition_id")
                            if not cid:
                                continue
                            s_tokens = cond_chems.setdefault(cid, set())
                            for key in ("agent_name", "agent_identifier", "canonical_chemical_id", "dtxsid", "casrn"):
                                v = exp.get(key)
                                v_val = v.get("normalized_value", v.get("original_value")) if isinstance(v, dict) else v
                                if v_val:
                                    for part in str(v_val).replace("+", ";").replace("|", ";").split(";"):
                                        p = part.strip().lower()
                                        if p:
                                            s_tokens.add(p)
                        # Check shared controls linked to held-out treatments when training_chemical_ids is set
                        held_out_cids = {cid for cid, toks in cond_chems.items() if toks & held_chems}
                        shared_ctrl_cids: set[str] = set()
                        if train_chems:
                            for rel in sanitized_metadata.get("treatment_control_relationships", []):
                                trt_cids = set(rel.get("treatment_condition_ids") or ())
                                if trt_cids & held_out_cids:
                                    shared_ctrl_cids.update(rel.get("matched_control_condition_ids") or ())

                        allowed_cids: set[str] = set()
                        all_cids = {c.get("condition_id") for c in sanitized_metadata.get("conditions", []) if c.get("condition_id")} | set(cond_chems.keys())
                        for cid in all_cids:
                            toks = cond_chems.get(cid, set())
                            if toks & held_chems:
                                continue
                            if cid in shared_ctrl_cids and not toks:
                                continue
                            if train_chems and toks and not toks.issubset(train_chems):
                                continue
                            allowed_cids.add(cid)

                        if sample_meta_df is not None and "condition_id" in sample_meta_df.columns:
                            keep_sids = [
                                sid for sid in expr_df.columns
                                if sid in sample_meta_df.index and sample_meta_df.loc[sid, "condition_id"] in allowed_cids
                            ]
                            expr_df = expr_df[keep_sids]

                # Independently evaluate within-study co-expression and cross-condition co-response
                from src.features.coresponse.cross_condition import analyze_cross_condition_coresponse
                from src.features.coresponse.qc import audit_biological_network_qc
                from src.features.coresponse.serialization import export_network_to_csv, export_topology_metrics_to_csv
                from src.features.coresponse.topology import compute_gene_network_topology

                net, coresp_summary = analyze_within_study_coexpression(
                    expression_matrix=expr_df,
                    study_id=config.dataset_id,
                    sample_metadata=sample_meta_df,
                    allow_negative_log_values=(expr_scale_note == "processed_already_log_transformed"),
                )
                if config.held_out_chemical_ids or config.held_out_study_family_ids:
                    is_iso, iso_violations = verify_partition_isolation(
                        net,
                        set(config.held_out_chemical_ids or ()),
                        held_out_study_families=set(config.held_out_study_family_ids or ()),
                    )
                    if not is_iso:
                        raise RuntimeError(f"Stage 8B partition isolation violation: {iso_violations}")

                cross_net = None
                cross_summary = None
                st8b_output_files: list[str] = []
                if registry is not None:
                    train_chem_filter: set[str] | None = None
                    if config.training_chemical_ids is not None or config.held_out_chemical_ids is not None:
                        held_l = {c.strip().lower() for c in (config.held_out_chemical_ids or ()) if c.strip()}
                        train_l = {c.strip().lower() for c in (config.training_chemical_ids or ()) if c.strip()}
                        train_chem_filter = {
                            r.compound_id
                            for r in registry.records
                            if r.compound_id.strip().lower() not in held_l
                            and r.compound_name.strip().lower() not in held_l
                            and (not train_l or r.compound_id.strip().lower() in train_l or r.compound_name.strip().lower() in train_l)
                        }
                    part_mode = (
                        PartitionAssignment.TRAINING_ONLY
                        if (config.training_chemical_ids is not None or config.held_out_chemical_ids is not None)
                        else PartitionAssignment.DESCRIPTIVE_EXPLORATION
                    )
                    cross_net, cross_summary = analyze_cross_condition_coresponse(
                        registry=registry,
                        network_id=f"coresponse_{config.dataset_id}",
                        network_name=f"Cross-Condition Co-Response Network ({config.dataset_id})",
                        training_chemicals=train_chem_filter,
                        partition_assignment=part_mode,
                    )
                    if config.held_out_chemical_ids or config.held_out_study_family_ids:
                        c_iso, c_viol = verify_partition_isolation(
                            cross_net,
                            set(config.held_out_chemical_ids or ()),
                            held_out_study_families=set(config.held_out_study_family_ids or ()),
                        )
                        if not c_iso:
                            raise RuntimeError(f"Stage 8B cross-condition partition isolation violation: {c_viol}")
                    if cross_summary.is_eligible:
                        cross_qc = audit_biological_network_qc(
                            cross_net,
                            held_out_chemicals=set(config.held_out_chemical_ids or ()),
                        )
                        if not cross_qc.is_valid:
                            raise RuntimeError(f"Stage 8B cross-condition QC failed: {cross_qc.findings}")
                        if cross_net.edge_count > 0:
                            edges_p = run_dir / "stage8b_cross_condition_edges.csv"
                            export_network_to_csv(cross_net, edges_p)
                            created_artifacts["stage8b_cross_condition_edges.csv"] = edges_p
                            st8b_output_files.append("stage8b_cross_condition_edges.csv")
                        topo_metrics = compute_gene_network_topology(cross_net)
                        if topo_metrics:
                            topo_p = run_dir / "stage8b_cross_condition_topology.csv"
                            export_topology_metrics_to_csv(topo_metrics, topo_p)
                            created_artifacts["stage8b_cross_condition_topology.csv"] = topo_p
                            st8b_output_files.append("stage8b_cross_condition_topology.csv")

                network_summary = cross_summary if (cross_summary is not None and cross_summary.is_eligible and not coresp_summary.is_eligible) else coresp_summary
                st8b_dur = time.perf_counter() - t0
                st8b_end = datetime.now(timezone.utc).isoformat()

                within_ok = bool(coresp_summary.is_eligible)
                cross_ok = bool(cross_summary is not None and cross_summary.is_eligible)

                if not within_ok and not cross_ok:
                    if expr_scale_note == "no_sample_level_expression_matrix":
                        elig_code = "BLOCKED_NO_SAMPLE_EXPRESSION_MATRIX"
                    elif "Heterogeneous" in str(coresp_summary.scientific_limitations):
                        elig_code = "BLOCKED_HETEROGENEOUS_CONDITIONS"
                    else:
                        elig_code = "BLOCKED_INSUFFICIENT_SAMPLES"
                    stage_records["stage_8b_coresponse"] = StageExecutionRecord(
                        stage_id="stage_8b_coresponse",
                        stage_name="Gene Co-Response & Network Modules",
                        status=StageStatus.BLOCKED,
                        start_time_utc=st8b_start,
                        end_time_utc=st8b_end,
                        duration_seconds=st8b_dur,
                        metrics={
                            "eligibility": elig_code,
                            "expression_scale": expr_scale_note,
                            "reason": coresp_summary.scientific_limitations,
                            "inferred_edges": 0,
                            "within_study_status": str(coresp_summary.status),
                            "cross_condition_status": str(cross_summary.status) if cross_summary else "NOT_RUN",
                            "cross_condition_reason": cross_summary.scientific_limitations if cross_summary else "No Stage 8A registry",
                        },
                        warnings=(coresp_summary.scientific_limitations,),
                    )
                    logger.info(f"Stage 8B co-response network learning blocked: {coresp_summary.scientific_limitations}")
                else:
                    stage_records["stage_8b_coresponse"] = StageExecutionRecord(
                        stage_id="stage_8b_coresponse",
                        stage_name="Gene Co-Response & Network Modules",
                        status=StageStatus.PASSED,
                        start_time_utc=st8b_start,
                        end_time_utc=st8b_end,
                        duration_seconds=st8b_dur,
                        output_files=tuple(st8b_output_files),
                        metrics={
                            "expression_scale": expr_scale_note,
                            "partition_mode": "TRAINING_ONLY" if (config.training_chemical_ids is not None or config.held_out_chemical_ids is not None) else "DESCRIPTIVE_EXPLORATION",
                            "within_study_eligible": within_ok,
                            "within_study_status": str(coresp_summary.status),
                            "cross_condition_eligible": cross_ok,
                            "cross_condition_status": str(cross_summary.status) if cross_summary else "NOT_RUN",
                            "evaluated_genes": cross_summary.evaluated_genes_count if (cross_ok and not within_ok and cross_summary is not None) else coresp_summary.evaluated_genes_count,
                            "evaluated_samples": coresp_summary.evaluated_samples_count,
                            "evaluated_conditions": cross_summary.evaluated_conditions_count if cross_summary else 0,
                            "evaluated_chemicals": cross_summary.evaluated_chemicals_count if cross_summary else 0,
                            "inferred_edges": (coresp_summary.inferred_edges_count if within_ok else 0) + (cross_summary.inferred_edges_count if (cross_ok and cross_summary is not None) else 0),
                        },
                    )
            except Exception as exc:
                st8b_dur = time.perf_counter() - t0
                stage_records["stage_8b_coresponse"] = StageExecutionRecord(
                    stage_id="stage_8b_coresponse",
                    stage_name="Gene Co-Response & Network Modules",
                    status=StageStatus.FAILED,
                    start_time_utc=st8b_start,
                    end_time_utc=datetime.now(timezone.utc).isoformat(),
                    duration_seconds=st8b_dur,
                    errors=(str(exc),),
                )
    else:
        stage_records["stage_8b_coresponse"] = StageExecutionRecord(
            stage_id="stage_8b_coresponse",
            stage_name="Gene Co-Response & Network Modules",
            status=StageStatus.SKIPPED,
            start_time_utc=datetime.now(timezone.utc).isoformat(),
            end_time_utc=datetime.now(timezone.utc).isoformat(),
            duration_seconds=0.0,
        )

    # 16. Stage 8C: Pathway & Signaling GSEA
    gsea_dataset: Any = None
    all_go_results: list[Any] = []
    all_kegg_results: list[Any] = []
    all_eligible_universe: list[Any] = []
    all_retained_non_entrez: list[Any] = []
    st8c_errors: list[str] = []

    if config.enable_stage8c and contrast_results_list:
        (
            stage_records["stage_8c_pathway"],
            gsea_dataset,
            all_go_results,
            all_kegg_results,
            all_eligible_universe,
            all_retained_non_entrez,
            st8c_errors,
        ) = _execute_stage8c_pathway(
            run_dir=run_dir,
            dataset_id=config.dataset_id,
            run_id=run_id,
            contrast_results_list=contrast_results_list,
            software_versions=software_versions,
            gene_reference=gene_reference,
            r_binary_path=config.r_binary_path,
            timeout_seconds=config.timeout_seconds,
            resume_stage8c_from_dir=config.resume_stage8c_from_dir,
            expected_gsea_software_versions=config.expected_gsea_software_versions,
            expected_gsea_parameters=config.expected_gsea_parameters,
            mock_gsea_runner=mock_gsea_runner,
            created_artifacts=created_artifacts,
            logger=logger,
        )
    else:
        stage_records["stage_8c_pathway"] = StageExecutionRecord(
            stage_id="stage_8c_pathway",
            stage_name="Pathway & Signaling GSEA",
            status=StageStatus.SKIPPED,
            start_time_utc=datetime.now(timezone.utc).isoformat(),
            end_time_utc=datetime.now(timezone.utc).isoformat(),
            duration_seconds=0.0,
        )

    # 17. Stage 8D: Compound-Gene-Pathway Evidence Synthesis (memory-bounded per-contrast streaming)
    evidence_dataset: Any = None
    if config.enable_stage8d and registry is not None:
        stage_records["stage_8d_evidence"], evidence_dataset = _execute_stage8d_evidence(
            run_dir=run_dir,
            dataset_id=config.dataset_id,
            registry=registry,
            all_go_results=all_go_results,
            all_kegg_results=all_kegg_results,
            retain_per_contrast_stage8d_csvs=config.retain_per_contrast_stage8d_csvs,
            created_artifacts=created_artifacts,
            logger=logger,
        )
    else:
        stage_records["stage_8d_evidence"] = StageExecutionRecord(
            stage_id="stage_8d_evidence",
            stage_name="Compound-Gene-Pathway Evidence",
            status=StageStatus.SKIPPED,
            start_time_utc=datetime.now(timezone.utc).isoformat(),
            end_time_utc=datetime.now(timezone.utc).isoformat(),
            duration_seconds=0.0,
        )

    # Determine overall status
    overall_status = StageStatus.PASSED
    if any(s.status == StageStatus.FAILED for s in stage_records.values()):
        overall_status = StageStatus.FAILED
    elif stage_records.get("stage_7b_deseq2") and stage_records["stage_7b_deseq2"].status == StageStatus.BLOCKED:
        overall_status = StageStatus.BLOCKED

    return _finalize_run(
        run_id=run_id,
        dataset_id=config.dataset_id,
        route_name=effective_route,
        overall_status=overall_status,
        stage_records=stage_records,
        created_artifacts=created_artifacts,
        run_dir=run_dir,
        run_store=run_store,
        config=config,
        software_versions=software_versions,
        input_assets_manifest=input_assets_manifest,
        start_iso=start_iso,
        logger=logger,
        contrast_results=tuple(contrast_results_list),
        registry=registry,
        gsea_dataset=gsea_dataset,
        network_summary=network_summary,
        evidence_dataset=evidence_dataset,
    )


def _finalize_run(
    run_id: str,
    dataset_id: str,
    route_name: str,
    overall_status: StageStatus,
    stage_records: dict[str, StageExecutionRecord],
    created_artifacts: dict[str, Path],
    run_dir: Path,
    run_store: CanonicalRunStore,
    config: AnalysisRunConfig,
    software_versions: dict[str, str],
    input_assets_manifest: list[dict[str, Any]],
    start_iso: str,
    logger: logging.Logger,
    error_message: str | None = None,
    contrast_results: tuple[Any, ...] = (),
    registry: Any = None,
    gsea_dataset: Any = None,
    network_summary: Any = None,
    evidence_dataset: Any = None,
) -> UnifiedPipelineResult:
    """Finalize run manifest, checksums, stage status, and registry."""
    end_iso = datetime.now(timezone.utc).isoformat()

    # Compute checksums for all created artifacts
    artifact_checksums: dict[str, str] = {}
    for rel_name, fpath in created_artifacts.items():
        if fpath.is_file():
            artifact_checksums[rel_name] = sha256_file(fpath)

    # Compute deterministic analysis fingerprint
    params = config.to_dict()
    try:
        from src.pipeline.fingerprint import compute_analysis_fingerprint
        fp = compute_analysis_fingerprint(config, code_version=software_versions.get("git_commit_sha", "unknown"))
        params["analysis_fingerprint"] = fp.fingerprint_hash
        params["fingerprint_breakdown"] = fp.to_dict()
    except Exception as exc:
        logger.warning(f"Could not compute analysis fingerprint: {exc}")

    manifest = AnalysisRunManifest(
        run_id=run_id,
        dataset_id=dataset_id,
        route_name=route_name,
        start_time_utc=start_iso,
        end_time_utc=end_iso,
        overall_status=overall_status,
        git_commit_sha=software_versions.get("git_commit_sha", "unknown"),
        software_versions=software_versions,
        parameters=params,
        input_assets=tuple(input_assets_manifest),
        stages=tuple(stage_records.values()),
        artifacts=artifact_checksums,
        canonical_output_dir=str(run_dir),
    )

    # Save manifest, stage summary, and register completed run
    run_store.save_manifest(run_dir, manifest)
    run_store.save_stage_status_summary(run_dir, tuple(stage_records.values()))
    run_store.register_completed_run(manifest)

    logger.info(f"Run '{run_id}' finalized with overall status '{overall_status}'. Manifest and {len(artifact_checksums)} artifacts saved.")

    return UnifiedPipelineResult(
        run_id=run_id,
        dataset_id=dataset_id,
        manifest=manifest,
        canonical_output_dir=run_dir,
        stage_records=stage_records,
        artifacts=created_artifacts,
        contrast_results=contrast_results,
        registry=registry,
        gsea_dataset=gsea_dataset,
        network_summary=network_summary,
        evidence_dataset=evidence_dataset,
        error_message=error_message,
    )
