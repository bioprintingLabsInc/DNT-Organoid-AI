"""Execute official tximport + DESeq2 and downstream Stages 8A-8D for GSE222509."""

from __future__ import annotations

import json
import os
from pathlib import Path
import sys
import tempfile

os.chdir(r"C:\Projects\DNT-Organoid-AI")
sys.path.insert(0, r"C:\Projects\DNT-Organoid-AI")

import pandas as pd

from src.differential_expression.tximport_deseq2_runner import (
    extract_salmon_tar_by_gsm,
    run_tximport_deseq2_for_contrast,
)
from src.features.cross_study.qc import audit_registry_qc
from src.features.cross_study.registry import build_condition_gene_response_registry
from src.features.cross_study.serialization import export_registry_to_csv
from src.pipeline.models import StageStatus
from src.pipeline.orchestrator import (
    _execute_stage8c_pathway,
    _execute_stage8d_evidence,
    _get_cached_gene_reference,
)
from src.pipeline.storage import generate_run_id, probe_runtime_environment
from src.response_builder.builder import build_response_contrasts
from src.response_builder.models import ContrastStatus

R_BIN = r"C:\Users\chari\.r\R-4.4.3\bin\x64\Rscript.exe"
TAR_PATH = Path("data/raw/GSE222509/GSE222509_RAW.tar")
META_PATH = Path("data/metadata/GSE222509_canonical_metadata.json")
OUT_BASE = Path("outputs/runs")


def build_stage8a_status_record(registry_records_count: int, qc_8a: Any) -> dict[str, Any]:
    """Derive Stage 8A status strictly from audit_registry_qc().is_valid."""
    return {
        "status": "PASSED" if bool(getattr(qc_8a, "is_valid", False)) else "FAILED",
        "total_records": registry_records_count,
        "is_qc_valid": bool(getattr(qc_8a, "is_valid", False)),
    }


def main() -> None:
    meta = json.loads(META_PATH.read_text(encoding="utf-8"))
    gene_ref = _get_cached_gene_reference()

    # Build canonical contrast directly from verified metadata (preserving exact GSMs & replicates)
    from types import SimpleNamespace
    from src.normalization.models import Status as NormalizationStatus
    sids_all = tuple(s["sample_id"] for s in meta["samples"])
    norm_stub = SimpleNamespace(
        source_asset_id="asset_exp_GSE222509_01_counts",
        reference_identity="ensembl_112",
        builder_version="1.0.0",
        cohort_results=[
            SimpleNamespace(
                cohort=SimpleNamespace(cohort_id="cohort_exp_GSE222509_01_bulk", sample_ids=sids_all),
                cohort_id="cohort_exp_GSE222509_01_bulk",
                sample_ids=sids_all,
                size_factors=(),
                status=NormalizationStatus.PASS,
            )
        ]
    )
    c_ds = build_response_contrasts(norm_stub, meta)  # type: ignore[arg-type]
    eligible = [c for c in c_ds.contrasts if str(c.status) == str(ContrastStatus.ELIGIBLE)]
    assert len(eligible) == 1, f"Expected 1 eligible contrast, got {len(eligible)}"
    contrast = eligible[0]

    run_id = generate_run_id("GSE222509_TXIMPORT")
    run_dir = OUT_BASE / run_id
    run_dir.mkdir(parents=True, exist_ok=True)
    sw = probe_runtime_environment(R_BIN)
    created_artifacts: dict[str, Path] = {}

    with tempfile.TemporaryDirectory(prefix="gse222509_sf_") as sf_tmp:
        gsm_files = extract_salmon_tar_by_gsm(TAR_PATH, Path(sf_tmp))
        cr, r_meta = run_tximport_deseq2_for_contrast(
            contrast=contrast,
            sample_quant_files=gsm_files,
            sample_metadata=meta.get("samples", []),
            gene_reference=gene_ref,
            r_binary_path=R_BIN,
            timeout_seconds=900,
        )

    # Export Stage 7B deseq2_results.csv
    de_rows = [
        {
            "contrast_id": cr.contrast_id,
            "dataset_id": "GSE222509",
            "canonical_gene_id": g.canonical_gene_id,
            "approved_symbol": g.approved_symbol,
            "base_mean": g.base_mean,
            "log2_fold_change": g.log2_fold_change,
            "lfc_standard_error": g.lfc_standard_error,
            "wald_statistic": g.wald_statistic,
            "p_value": g.p_value,
            "adjusted_p_value_bh": g.adjusted_p_value_bh,
            "result_status": g.result_status,
            "analysis_method": "deseq2_tximport_wald",
            "test_statistic_type": "wald",
            "treatment_gsm_ids": ";".join(cr.treatment_sample_ids),
            "control_gsm_ids": ";".join(cr.control_sample_ids),
        }
        for g in cr.gene_results
    ]
    de_csv = run_dir / "deseq2_results.csv"
    pd.DataFrame(de_rows).to_csv(de_csv, index=False)
    created_artifacts["deseq2_results.csv"] = de_csv

    # Stage 8A
    registry = build_condition_gene_response_registry(
        [cr],
        registry_id=f"reg_{run_id}",
        contrast_metadata_map={
            cr.contrast_id: {
                "analysis_method": "deseq2_tximport_wald",
                "test_statistic_type": "wald",
            }
        },
    )
    qc_8a = audit_registry_qc(registry, [cr])
    stage_8a_rec = build_stage8a_status_record(len(registry.records), qc_8a)
    if stage_8a_rec["status"] != "PASSED":
        raise RuntimeError(f"Stage 8A QC failed; halting downstream Stage 8D consumption: {qc_8a}")
    reg_csv = run_dir / "condition_gene_response_registry.csv"
    export_registry_to_csv(registry, reg_csv)
    created_artifacts["condition_gene_response_registry.csv"] = reg_csv

    # Stage 8B: 1 contrast -> scientifically blocked (BLOCKED_INSUFFICIENT_CONTRASTS)
    stage_8b = {
        "status": "BLOCKED",
        "eligibility": "BLOCKED_INSUFFICIENT_CONTRASTS",
        "reason": "Empirical data-adaptive co-response network learning requires multiple independent contrasts across varied conditions.",
    }

    # Stage 8C
    st8c_rec, _, all_go, all_kegg, _, _, st8c_errs = _execute_stage8c_pathway(
        run_dir=run_dir,
        dataset_id="GSE222509",
        run_id=run_id,
        contrast_results_list=[cr],
        software_versions=sw,
        gene_reference=gene_ref,
        r_binary_path=R_BIN,
        timeout_seconds=1200,
        created_artifacts=created_artifacts,
    )

    # Stage 8D
    st8d_rec, _ = _execute_stage8d_evidence(
        run_dir=run_dir,
        dataset_id="GSE222509",
        registry=registry,
        all_go_results=all_go,
        all_kegg_results=all_kegg,
        retain_per_contrast_stage8d_csvs=False,
        created_artifacts=created_artifacts,
    )

    sig_fdr05 = sum(1 for g in cr.gene_results if g.adjusted_p_value_bh is not None and g.adjusted_p_value_bh < 0.05)
    summary = {
        "dataset_id": "GSE222509",
        "run_id": run_id,
        "run_dir": str(run_dir.resolve()),
        "contrast_id": cr.contrast_id,
        "treatment_gsms": list(cr.treatment_sample_ids),
        "control_gsms": list(cr.control_sample_ids),
        "design_formula": cr.design_formula,
        "r_environment": cr.r_environment_info,
        "tx_reference_overlap": r_meta.get("tx_reference_overlap"),
        "counts_summary": r_meta.get("counts_summary"),
        "significant_degs_fdr05": sig_fdr05,
        "stage_8a": stage_8a_rec,
        "stage_8b": stage_8b,
        "stage_8c": {"status": str(st8c_rec.status), "metrics": st8c_rec.metrics, "errors": st8c_errs},
        "stage_8d": {"status": str(st8d_rec.status), "metrics": st8d_rec.metrics},
    }
    (run_dir / "gse222509_tximport_run_manifest.json").write_text(json.dumps(summary, indent=2, default=str), encoding="utf-8")
    Path("docs/results/scientific_audit/evidence/gse222509_tximport_downstream_summary.json").write_text(
        json.dumps(summary, indent=2, default=str), encoding="utf-8"
    )
    print(json.dumps(summary, indent=2, default=str))


if __name__ == "__main__":
    main()
