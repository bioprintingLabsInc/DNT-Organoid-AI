"""Transcript-length-aware differential expression runner using official Bioconductor tximport + DESeq2."""

from __future__ import annotations

import csv
import json
from pathlib import Path
import subprocess
import tarfile
import tempfile
from typing import Any

from src.differential_expression.design import DesignResolver
from src.differential_expression.models import (
    ContrastStatus,
    DifferentialExpressionContrastResult,
    DifferentialExpressionDataset,
    GeneDifferentialExpressionResult,
)
from src.gene_harmonization.reference import GeneReference
from src.normalization.r_bridge import resolve_r_binary
from src.response_builder.models import Status as BuildStatus

R_TXIMPORT_DESEQ2_SCRIPT = Path("scripts/r/run_tximport_deseq2.R")
DEFAULT_TX2GENE_PATH = Path("data/references/ensembl_transcript_to_gene.tsv")


def _opt_float(val: Any) -> float | None:
    if val is None:
        return None
    try:
        f = float(val)
    except (TypeError, ValueError):
        return None
    if f != f:  # NaN
        return None
    return f


def run_tximport_deseq2_for_contrast(
    *,
    contrast: Any,
    sample_quant_files: dict[str, Path],
    sample_metadata: list[dict[str, Any]],
    gene_reference: GeneReference,
    tx2gene_path: Path = DEFAULT_TX2GENE_PATH,
    r_binary_path: str = "Rscript",
    r_script_path: Path = R_TXIMPORT_DESEQ2_SCRIPT,
    timeout_seconds: int = 900,
) -> tuple[DifferentialExpressionContrastResult, dict[str, Any]]:
    """Run official Bioconductor tximport + DESeq2DataSetFromTximport for a single eligible contrast."""
    r_bin = resolve_r_binary(r_binary_path)
    if not r_bin:
        raise RuntimeError("Could not resolve Rscript binary for tximport + DESeq2.")
    if not r_script_path.exists():
        raise FileNotFoundError(f"Missing R script: {r_script_path}")
    if not tx2gene_path.exists():
        raise FileNotFoundError(f"Missing tx2gene reference: {tx2gene_path}")

    resolved_design = DesignResolver.resolve(contrast, sample_metadata)
    if str(resolved_design.status) != str(ContrastStatus.ELIGIBLE):
        raise RuntimeError(
            f"Contrast '{contrast.contrast_id}' blocked by DesignResolver ({resolved_design.status}): "
            f"{resolved_design.rationale}"
        )
    formula_str = resolved_design.formula
    sample_meta_by_id = {s["sample_id"]: s for s in sample_metadata if isinstance(s, dict) and s.get("sample_id")}

    with tempfile.TemporaryDirectory(prefix="dnt_txi_") as tmpdir:
        tdir = Path(tmpdir)
        s_tsv = tdir / "samples.tsv"
        o_json = tdir / "txi_deseq2_out.json"

        with open(s_tsv, "w", encoding="utf-8", newline="") as f:
            w = csv.writer(f, delimiter="\t")
            w.writerow(["sample_id", "quant_file", "condition", "batch", "biological_source"])
            for arm, sids in (("control", contrast.control_sample_ids), ("treatment", contrast.treatment_sample_ids)):
                for sid in sids:
                    qpath = sample_quant_files.get(sid)
                    if qpath is None or not Path(qpath).is_file():
                        raise FileNotFoundError(f"Missing Salmon quantification file for sample '{sid}': {qpath}")
                    sm = sample_meta_by_id.get(sid, {})
                    bval = ""
                    for bk in ("experimental_batch_id", "batch_id", "sequencing_batch_id"):
                        v = sm.get(bk)
                        bv = v.get("normalized_value", v.get("original_value")) if isinstance(v, dict) else v
                        if bv:
                            bval = str(bv)
                            break
                    bs_val = sm.get("biological_source_id") or ""
                    if "batch" in formula_str and not bval:
                        raise RuntimeError(f"Design formula '{formula_str}' requires batch metadata for sample '{sid}'.")
                    if "biological_source" in formula_str and not bs_val:
                        raise RuntimeError(f"Design formula '{formula_str}' requires biological_source metadata for sample '{sid}'.")
                    w.writerow([sid, str(Path(qpath).resolve()), arm, bval, str(bs_val)])

        proc = subprocess.run(
            [r_bin, str(r_script_path), str(s_tsv), str(tx2gene_path), str(o_json), formula_str],
            capture_output=True,
            text=True,
            timeout=timeout_seconds,
            check=False,
        )
        if proc.returncode != 0 or not o_json.exists():
            raise RuntimeError(f"tximport + DESeq2 failed for {contrast.contrast_id}: {proc.stderr or proc.stdout}")
        out_data = json.loads(o_json.read_text(encoding="utf-8"))

    gene_res = []
    for row in out_data.get("results", []):
        gid = str(row["gene_id"])
        rec = gene_reference._by_ensembl.get(gid)
        sym = rec.gene_symbol if rec is not None else None
        gene_res.append(
            GeneDifferentialExpressionResult(
                canonical_gene_id=gid,
                approved_symbol=sym,
                base_mean=_opt_float(row.get("baseMean")) or 0.0,
                log2_fold_change=_opt_float(row.get("log2FoldChange")),
                lfc_standard_error=_opt_float(row.get("lfcSE")),
                wald_statistic=_opt_float(row.get("stat")),
                p_value=_opt_float(row.get("pvalue")),
                adjusted_p_value_bh=_opt_float(row.get("padj")),
                result_status=str(row.get("result_status") or "OK"),
            )
        )

    cr = DifferentialExpressionContrastResult(
        contrast_id=contrast.contrast_id,
        study_id=contrast.study_id,
        experiment_id=contrast.experiment_id,
        cohort_id=contrast.cohort_id,
        relationship_id=contrast.relationship_id,
        treatment_condition_id=contrast.treatment_condition_id,
        matched_control_condition_ids=contrast.matched_control_condition_ids,
        treatment_sample_ids=contrast.treatment_sample_ids,
        control_sample_ids=contrast.control_sample_ids,
        treatment_biological_replicate_ids=contrast.treatment_biological_replicate_ids,
        control_biological_replicate_ids=contrast.control_biological_replicate_ids,
        treatment_replicate_count=contrast.treatment_replicate_count,
        control_replicate_count=contrast.control_replicate_count,
        agent_name=getattr(contrast, "agent_name", None),
        agent_identifier=getattr(contrast, "agent_identifier", None),
        concentration_or_dose=getattr(contrast, "concentration_or_dose", None),
        concentration_or_dose_unit=getattr(contrast, "concentration_or_dose_unit", None),
        exposure_duration=getattr(contrast, "exposure_duration", None),
        exposure_duration_unit=getattr(contrast, "exposure_duration_unit", None),
        developmental_age_or_stage_at_exposure=getattr(contrast, "developmental_age_or_stage_at_exposure", None),
        treatment_collection_age_or_stage=getattr(contrast, "treatment_collection_age_or_stage", None),
        control_collection_age_or_stage=getattr(contrast, "control_collection_age_or_stage", None),
        biological_source_ids=getattr(contrast, "biological_source_ids", ()),
        organoid_context_ids=getattr(contrast, "organoid_context_ids", ()),
        design_formula=formula_str,
        design_rationale=resolved_design.rationale,
        gene_results=tuple(gene_res),
        total_input_genes_count=int(out_data.get("counts_summary", {}).get("total_genes_in_txi", len(gene_res))),
        status=ContrastStatus.ELIGIBLE,
        r_environment_info={"r_version": out_data.get("r_version"), "packages": out_data.get("packages")},
        de_version="deseq2_tximport_v1",
    )
    return cr, out_data


def extract_salmon_tar_by_gsm(tar_path: Path, extract_dir: Path) -> dict[str, Path]:
    """Extract Salmon quant files from a GEO *_RAW.tar archive, keyed by GSM accession."""
    extract_dir.mkdir(parents=True, exist_ok=True)
    out: dict[str, Path] = {}
    with tarfile.open(tar_path, "r") as tf:
        for member in tf.getmembers():
            if not member.isfile():
                continue
            fname = Path(member.name).name
            gsm = fname.split("_", 1)[0]
            dest = extract_dir / fname
            with tf.extractfile(member) as src_f, open(dest, "wb") as dst_f:  # type: ignore[union-attr]
                dst_f.write(src_f.read())
            out[gsm] = dest
    return out
