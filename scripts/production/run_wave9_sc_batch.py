#!/usr/bin/env python3
"""Wave 9 Controlled Production Batch Launch Script (Single-Cell Pseudobulk).

Execution Git Commit: 3fbe13946149bdc0fcbbc35c79365ed35b49e8ca
Datasets:
  - GSE286054 (14 GSMs / 33,647 cells x 38,606 genes, 1 contrast: Methamphetamine 5 uM 1w)
  - GSE316010 (12 GSMs / 129,656 cells x 38,606 genes, 1 contrast: Manganese 250 uM 48h)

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
    cfg286 = AnalysisRunConfig(
        dataset_id="GSE286054",
        input_path=REPO_ROOT / "data/raw/GSE286054/GSE286054_raw_umi.h5ad",
        canonical_metadata=json.loads((REPO_ROOT / "data/metadata/GSE286054_canonical_metadata.json").read_text(encoding="utf-8")),
        output_base_dir=REPO_ROOT / "outputs/runs",
        timeout_seconds=3600,
        enable_single_cell_execution=True,
    )
    cfg316 = AnalysisRunConfig(
        dataset_id="GSE316010",
        input_path=REPO_ROOT / "data/raw/GSE316010/GSE316010_raw_umi.h5ad",
        canonical_metadata=json.loads((REPO_ROOT / "data/metadata/GSE316010_canonical_metadata.json").read_text(encoding="utf-8")),
        output_base_dir=REPO_ROOT / "outputs/runs",
        timeout_seconds=3600,
        enable_single_cell_execution=True,
    )

    plan = BatchExecutionPlan(
        configs=(cfg286, cfg316),
        continue_on_failure=True,
        skip_already_passed=True,
        run_preflight=True,
        force_run=False,
        allow_review_required=False,
        approved_datasets=("GSE286054", "GSE316010"),
        mock_deseq2_runner=None,
        mock_gsea_runner=None,
        output_base_dir=REPO_ROOT / "outputs/runs",
    )

    report = execute_governed_batch(plan)
    print(f"Batch ID: {report.batch_id} | Passed={report.passed_count} Blocked={report.blocked_count} Failed={report.failed_count} Skipped={report.skipped_count}")


if __name__ == "__main__":
    main()
