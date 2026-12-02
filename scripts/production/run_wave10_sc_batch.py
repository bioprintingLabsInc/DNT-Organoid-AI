#!/usr/bin/env python3
"""Wave 10 Controlled Production Batch Launch Script (GSE252522 scRNA-seq Pseudobulk).

Datasets:
  - GSE252522 (16 D70 organoid GSMs / 77,585 cells x 58,735 genes across FOK4 and 409b2 hiPSC lines,
    2 contrasts: 100 nM Dexamethasone 10 days vs DMSO vehicle)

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
    cfg252 = AnalysisRunConfig(
        dataset_id="GSE252522",
        input_path=REPO_ROOT / "data/raw/GSE252522/GSE252522_raw_umi.h5ad",
        canonical_metadata=json.loads((REPO_ROOT / "data/metadata/GSE252522_canonical_metadata.json").read_text(encoding="utf-8")),
        output_base_dir=REPO_ROOT / "outputs/runs",
        timeout_seconds=7200,
        enable_single_cell_execution=True,
    )

    plan = BatchExecutionPlan(
        configs=(cfg252,),
        continue_on_failure=True,
        skip_already_passed=True,
        run_preflight=True,
        force_run=False,
        allow_review_required=False,
        approved_datasets=("GSE252522",),
        mock_deseq2_runner=None,
        mock_gsea_runner=None,
        output_base_dir=REPO_ROOT / "outputs/runs",
    )

    report = execute_governed_batch(plan)
    print(f"Batch ID: {report.batch_id} | Passed={report.passed_count} Blocked={report.blocked_count} Failed={report.failed_count} Skipped={report.skipped_count}")


if __name__ == "__main__":
    main()
