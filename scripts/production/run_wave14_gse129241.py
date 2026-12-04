#!/usr/bin/env python3
"""Wave 14b Controlled Production Batch Launch Script (GSE129241 FPKM -> limma-trend)."""

import json
import logging
import sys
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO_ROOT))

from src.pipeline.batch import BatchExecutionPlan, execute_governed_batch
from src.pipeline.models import AnalysisRunConfig

logging.basicConfig(level=logging.INFO, format="%(asctime)s [%(levelname)s] %(name)s: %(message)s")


def main() -> None:
    r_bin = r"C:/Users/chari/.r/R-4.4.3/bin/x64/Rscript.exe"
    if not Path(r_bin).exists():
        r_bin = "Rscript"

    cfg129 = AnalysisRunConfig(
        dataset_id="GSE129241",
        input_path=REPO_ROOT / "data/raw/GSE129241/GSE129241_log2fpkm_matrix.tsv.gz",
        canonical_metadata=json.loads((REPO_ROOT / "data/metadata/GSE129241_canonical_metadata.json").read_text(encoding="utf-8")),
        output_base_dir=REPO_ROOT / "outputs/runs",
        r_binary_path=r_bin,
        timeout_seconds=3600,
        enable_processed_execution=True,
        collision_disposition={
            "decision": "EXCLUDE_COLLIDING_FEATURES",
            "rationale": (
                "GSE129241 author-supplied Cuffdiff FPKM tables (Supplementary_Table_T1_final.xlsx) use HGNC/alias "
                "gene symbols (23,541 genes). Harmonization to Ensembl 112/HGNC deterministically excludes colliding symbols."
            ),
            "reviewer": "Antigravity Scientific Governance Audit",
            "review_date": "2026-12-04",
        },
    )

    plan = BatchExecutionPlan(
        configs=(cfg129,),
        continue_on_failure=True,
        skip_already_passed=True,
        run_preflight=True,
        force_run=False,
        allow_review_required=False,
        approved_datasets=("GSE129241",),
        mock_deseq2_runner=None,
        mock_gsea_runner=None,
        output_base_dir=REPO_ROOT / "outputs/runs",
    )

    report = execute_governed_batch(plan)
    print(f"Batch ID: {report.batch_id} | Passed={report.passed_count} Blocked={report.blocked_count} Failed={report.failed_count} Skipped={report.skipped_count}")


if __name__ == "__main__":
    main()
