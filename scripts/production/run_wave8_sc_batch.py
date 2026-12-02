#!/usr/bin/env python3
"""Wave 8 Controlled Production Batch Launch Script (GSE186814 - SINGLE_CELL_OBJECT_PIPELINE).

Execution Git Commit: 3a0c17b1b51263b3697f93d11042f950b2906e0b
Dataset:
  - GSE186814 (4 GSM samples / 28,116 cells x 36,601 genes, 1 contrast: VPA 1 mM 72h vs untreated;
    pseudobulk aggregation per donor GSM -> BULK_RAW_COUNT_PIPELINE -> DESeq2 -> Stages 8A-8D).

Calls official execute_governed_batch() -> run_governed_pipeline() -> dispatch_route_execution().
"""

import json
import logging
import sys
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO_ROOT))

from src.pipeline.batch import BatchExecutionPlan, execute_governed_batch
from src.pipeline.models import AnalysisRunConfig

logging.basicConfig(
    level=logging.INFO,
    format="%(asctime)s [%(levelname)s] %(name)s: %(message)s",
)


def main() -> None:
    cfg186 = AnalysisRunConfig(
        dataset_id="GSE186814",
        input_path=REPO_ROOT / "data/raw/GSE186814/GSE186814_raw_umi.h5ad",
        canonical_metadata=json.loads((REPO_ROOT / "data/metadata/GSE186814_canonical_metadata.json").read_text(encoding="utf-8")),
        output_base_dir=REPO_ROOT / "outputs/runs",
        timeout_seconds=3600,
        enable_single_cell_execution=True,
    )

    plan = BatchExecutionPlan(
        configs=(cfg186,),
        continue_on_failure=True,
        skip_already_passed=True,
        run_preflight=True,
        force_run=False,
        allow_review_required=False,
        approved_datasets=("GSE186814",),
        mock_deseq2_runner=None,
        mock_gsea_runner=None,
        output_base_dir=REPO_ROOT / "outputs/runs",
    )

    report = execute_governed_batch(plan)
    print(f"Batch ID: {report.batch_id} | Passed={report.passed_count} Blocked={report.blocked_count} Failed={report.failed_count} Skipped={report.skipped_count}")


if __name__ == "__main__":
    main()
