"""Differential expression runner for unrounded fractional/estimated counts using DESeq2 median-of-ratios size factors + limma::voom."""

from __future__ import annotations

import csv
import json
import math
from pathlib import Path
import subprocess
import tempfile
from typing import Any

from src.differential_expression.design import DesignResolver
from src.differential_expression.models import (
    DifferentialExpressionContrastResult,
    DifferentialExpressionDataset,
    GeneDifferentialExpressionResult,
)
from src.normalization.r_bridge import resolve_r_binary
from src.response_builder.models import ContrastStatus, Status as BuildStatus

R_LIMMA_VOOM_SCRIPT = Path("scripts/r/run_limma_voom.R")
R_EDGER_TMM_SCRIPT = Path("scripts/r/run_edger_tmm.R")


def _run_r_count_de_pipeline(
    *,
    contrast_dataset: Any,
    harmonized_dataset: Any,
    sample_metadata: list[dict[str, Any]],
    r_script: Path,
    de_version: str,
    stat_col: str,
    p_col: str,
    fdr_col: str,
    r_binary_path: str = "Rscript",
    timeout_seconds: int = 600,
) -> DifferentialExpressionDataset:
    """Shared execution bridge for R count-based DE runners (limma-voom and edgeR-TMM)."""
    r_bin = resolve_r_binary(r_binary_path)
    if not r_bin:
        raise RuntimeError(f"Could not resolve Rscript binary for {de_version}.")
    if not r_script.exists():
        raise FileNotFoundError(f"Missing R script: {r_script}")

    hmat = harmonized_dataset.matrix
    if hmat is None:
        raise RuntimeError("HarmonizedDataset.matrix is None; cannot run limma-voom.")
    sample_ids = list(hmat.sample_ids)
    gene_symbol_map = {
        hg.canonical_gene_id: hg.approved_symbol
        for hg in getattr(harmonized_dataset, "genes", ())
        if getattr(hg, "canonical_gene_id", None)
    }
    colliding_indices: set[int] = set()
    for col in getattr(harmonized_dataset, "collisions", ()):
        colliding_indices.update(getattr(col, "source_indices", ()))
    h_genes = list(getattr(harmonized_dataset, "genes", ()))
    gene_rows: list[tuple[str, str | None, tuple[float, ...]]] = []
    for g_idx, gid in enumerate(hmat.gene_ids):
        if h_genes and g_idx < len(h_genes):
            hg = h_genes[g_idx]
            if (
                g_idx in colliding_indices
                or not getattr(hg, "canonical_gene_id", None)
                or "UNIQUELY_MAPPED" not in str(getattr(hg, "mapping_status", ""))
            ):
                continue
            canon_gid = hg.canonical_gene_id
            sym = getattr(hg, "approved_symbol", None)
        else:
            canon_gid = gid
            sym = gene_symbol_map.get(gid)
        vals = tuple(float(hmat.columns[s_idx][g_idx]) for s_idx in range(len(sample_ids)))
        gene_rows.append((canon_gid, sym, vals))
    sample_meta_by_id = {s["sample_id"]: s for s in sample_metadata if isinstance(s, dict) and s.get("sample_id")}

    design_resolver = DesignResolver()
    results_list: list[DifferentialExpressionContrastResult] = []

    for c in contrast_dataset.contrasts:
        if str(c.status) != str(ContrastStatus.ELIGIBLE):
            results_list.append(
                DifferentialExpressionContrastResult(
                    contrast_id=c.contrast_id,
                    study_id=c.study_id,
                    experiment_id=c.experiment_id,
                    cohort_id=c.cohort_id,
                    relationship_id=c.relationship_id,
                    treatment_condition_id=c.treatment_condition_id,
                    matched_control_condition_ids=c.matched_control_condition_ids,
                    treatment_sample_ids=c.treatment_sample_ids,
                    control_sample_ids=c.control_sample_ids,
                    treatment_biological_replicate_ids=c.treatment_biological_replicate_ids,
                    control_biological_replicate_ids=c.control_biological_replicate_ids,
                    treatment_replicate_count=c.treatment_replicate_count,
                    control_replicate_count=c.control_replicate_count,
                    status=ContrastStatus.BLOCKED,
                )
            )
            continue

        sub_sids = list(c.control_sample_ids) + list(c.treatment_sample_ids)
        col_indices = [sample_ids.index(sid) for sid in sub_sids]

        # Resolve design formula safely using DesignResolver
        resolved_design = DesignResolver.resolve(c, sample_metadata)
        formula_str = resolved_design.formula

        with tempfile.TemporaryDirectory(prefix="dnt_voom_") as tmpdir:
            tdir = Path(tmpdir)
            c_tsv = tdir / "counts.tsv"
            s_tsv = tdir / "samples.tsv"
            o_json = tdir / "voom_out.json"

            with open(c_tsv, "w", encoding="utf-8", newline="") as f:
                w = csv.writer(f, delimiter="\t")
                w.writerow(["gene_id"] + sub_sids)
                for gid, _, vals in gene_rows:
                    w.writerow([gid] + [vals[idx] for idx in col_indices])

            with open(s_tsv, "w", encoding="utf-8", newline="") as f:
                w = csv.writer(f, delimiter="\t")
                w.writerow(["sample_id", "condition", "batch", "biological_source"])
                for arm, sids in (("control", c.control_sample_ids), ("treatment", c.treatment_sample_ids)):
                    for sid in sids:
                        sm = sample_meta_by_id.get(sid, {})
                        bval = ""
                        for bk in ("experimental_batch_id", "batch_id", "sequencing_batch_id"):
                            v = sm.get(bk)
                            bv = v.get("normalized_value", v.get("original_value")) if isinstance(v, dict) else v
                            if bv:
                                bval = str(bv)
                                break
                        bs_val = sm.get("biological_source_id") or ""
                        w.writerow([sid, arm, bval, str(bs_val)])

            proc = subprocess.run(
                [r_bin, str(r_script), str(c_tsv), str(s_tsv), str(o_json), formula_str],
                capture_output=True,
                text=True,
                timeout=timeout_seconds,
                check=False,
            )
            if proc.returncode != 0 or not o_json.exists():
                raise RuntimeError(f"{de_version} failed for {c.contrast_id}: {proc.stderr or proc.stdout}")
            out_data = json.loads(o_json.read_text(encoding="utf-8"))

        def _build_gene_res(r: dict[str, Any]) -> GeneDifferentialExpressionResult:
            lfc_val = float(r["logFC"])
            raw_stat = float(r[stat_col])
            if de_version == "edger_tmm_qlf":
                signed_stat = math.copysign(math.sqrt(max(0.0, raw_stat)), lfc_val) if lfc_val != 0.0 else 0.0
                return GeneDifferentialExpressionResult(
                    canonical_gene_id=str(r["gene_id"]),
                    approved_symbol=gene_symbol_map.get(str(r["gene_id"])),
                    base_mean=float(r["base_mean"]),
                    log2_fold_change=lfc_val,
                    lfc_standard_error=None,
                    wald_statistic=signed_stat,
                    p_value=float(r[p_col]),
                    adjusted_p_value_bh=float(r[fdr_col]),
                    result_notes=f"edgeR_F={raw_stat:.6g}; signed_ranking=sign(log2FC)*sqrt(F)",
                    original_test_statistic=raw_stat,
                    test_statistic_type="signed_sqrt_quasi_likelihood_f",
                )
            return GeneDifferentialExpressionResult(
                canonical_gene_id=str(r["gene_id"]),
                approved_symbol=gene_symbol_map.get(str(r["gene_id"])),
                base_mean=float(r["base_mean"]),
                log2_fold_change=lfc_val,
                lfc_standard_error=None,
                wald_statistic=raw_stat,
                p_value=float(r[p_col]),
                adjusted_p_value_bh=float(r[fdr_col]),
                original_test_statistic=raw_stat,
                test_statistic_type="moderated_t",
            )

        gene_res = tuple(_build_gene_res(r) for r in out_data.get("results", []))
        results_list.append(
            DifferentialExpressionContrastResult(
                contrast_id=c.contrast_id,
                study_id=c.study_id,
                experiment_id=c.experiment_id,
                cohort_id=c.cohort_id,
                relationship_id=c.relationship_id,
                treatment_condition_id=c.treatment_condition_id,
                matched_control_condition_ids=c.matched_control_condition_ids,
                treatment_sample_ids=c.treatment_sample_ids,
                control_sample_ids=c.control_sample_ids,
                treatment_biological_replicate_ids=c.treatment_biological_replicate_ids,
                control_biological_replicate_ids=c.control_biological_replicate_ids,
                treatment_replicate_count=c.treatment_replicate_count,
                control_replicate_count=c.control_replicate_count,
                agent_name=getattr(c, "agent_name", None),
                agent_identifier=getattr(c, "agent_identifier", None),
                concentration_or_dose=getattr(c, "concentration_or_dose", None),
                concentration_or_dose_unit=getattr(c, "concentration_or_dose_unit", None),
                exposure_duration=getattr(c, "exposure_duration", None),
                exposure_duration_unit=getattr(c, "exposure_duration_unit", None),
                developmental_age_or_stage_at_exposure=getattr(c, "developmental_age_or_stage_at_exposure", None),
                treatment_collection_age_or_stage=getattr(c, "treatment_collection_age_or_stage", None),
                control_collection_age_or_stage=getattr(c, "control_collection_age_or_stage", None),
                biological_source_ids=getattr(c, "biological_source_ids", ()),
                organoid_context_ids=getattr(c, "organoid_context_ids", ()),
                design_formula=formula_str,
                design_rationale=resolved_design.rationale,
                gene_results=gene_res,
                total_input_genes_count=len(gene_rows),
                status=ContrastStatus.ELIGIBLE,
                r_environment_info={"r_version": out_data.get("r_version"), "packages": out_data.get("packages")},
                de_version=de_version,
            )
        )

    return DifferentialExpressionDataset(
        status=BuildStatus.PASS,
        findings=(),
        contrast_results=tuple(results_list),
        source_asset_id=getattr(contrast_dataset, "source_asset_id", "asset_1"),
        reference_identity=getattr(contrast_dataset, "reference_identity", "ensembl_112"),
        builder_version=getattr(contrast_dataset, "builder_version", "1.0.0"),
        de_version=de_version,
    )


def run_limma_voom_pipeline(
    *,
    contrast_dataset: Any,
    harmonized_dataset: Any,
    sample_metadata: list[dict[str, Any]],
    r_binary_path: str = "Rscript",
    timeout_seconds: int = 600,
) -> DifferentialExpressionDataset:
    """Execute DESeq2 median-of-ratios size factors + limma::voom on unrounded fractional counts."""
    return _run_r_count_de_pipeline(
        contrast_dataset=contrast_dataset,
        harmonized_dataset=harmonized_dataset,
        sample_metadata=sample_metadata,
        r_script=R_LIMMA_VOOM_SCRIPT,
        de_version="limma_voom_mor_v1",
        stat_col="t",
        p_col="P.Value",
        fdr_col="adj.P.Val",
        r_binary_path=r_binary_path,
        timeout_seconds=timeout_seconds,
    )


def run_edger_tmm_pipeline(
    *,
    contrast_dataset: Any,
    harmonized_dataset: Any,
    sample_metadata: list[dict[str, Any]],
    r_binary_path: str = "Rscript",
    timeout_seconds: int = 600,
) -> DifferentialExpressionDataset:
    """Execute Bioconductor edgeR::calcNormFactors(TMM) + glmQLFit/glmQLFTest on unrounded counts."""
    return _run_r_count_de_pipeline(
        contrast_dataset=contrast_dataset,
        harmonized_dataset=harmonized_dataset,
        sample_metadata=sample_metadata,
        r_script=R_EDGER_TMM_SCRIPT,
        de_version="edger_tmm_qlf",
        stat_col="stat_f",
        p_col="PValue",
        fdr_col="FDR",
        r_binary_path=r_binary_path,
        timeout_seconds=timeout_seconds,
    )
