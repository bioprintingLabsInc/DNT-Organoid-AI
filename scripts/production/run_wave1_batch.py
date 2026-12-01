#!/usr/bin/env python3
"""Wave 1 Controlled Production Batch Launch Script.

Execution Git Commit: 2eb499b165af4f24977e1ad813f2c8c105ef2f1b
Datasets:
  - GSE157676 (6 samples, 1 contrast; halted as BLOCKED at Stage 6C due to 65 symbol collisions, later resolved in run_gse157676_resolved.py)
  - GSE274212 (8 samples, 3 contrasts; PASSED: RUN_20261130_175615_GSE274212_a7c7914e)
  - GSE262517 (12 samples, 2 contrasts; PASSED: RUN_20261130_180441_GSE262517_9c7bc017)

Calls official execute_governed_batch() -> run_governed_pipeline() with real R/Bioconductor runners
(mock_deseq2_runner=None, mock_gsea_runner=None).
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
    datasets = ["GSE157676", "GSE274212", "GSE262517"]
    configs = []
    for gse in datasets:
        meta_path = REPO_ROOT / "data" / "metadata" / f"{gse}_canonical_metadata.json"
        count_path = REPO_ROOT / "data" / "raw" / gse / f"{gse}_counttable_justified.txt.gz"
        meta = json.loads(meta_path.read_text(encoding="utf-8"))
        configs.append(
            AnalysisRunConfig(
                dataset_id=gse,
                input_path=count_path,
                canonical_metadata=meta,
                output_base_dir=REPO_ROOT / "outputs" / "runs",
                design_formula="~ condition",
                enable_stage8a=True,
                enable_stage8b=True,
                enable_stage8c=True,
                enable_stage8d=True,
                timeout_seconds=1800,
            )
        )

    plan = BatchExecutionPlan(
        configs=tuple(configs),
        continue_on_failure=True,
        skip_already_passed=True,
        run_preflight=True,
        force_run=False,
        allow_review_required=False,
        mock_deseq2_runner=None,
        mock_gsea_runner=None,
        output_base_dir=REPO_ROOT / "outputs" / "runs",
    )

    report = execute_governed_batch(plan)
    print(f"Batch ID: {report.batch_id} | Passed={report.passed_count} Blocked={report.blocked_count} Failed={report.failed_count} Skipped={report.skipped_count}")


if __name__ == "__main__":
    main()
