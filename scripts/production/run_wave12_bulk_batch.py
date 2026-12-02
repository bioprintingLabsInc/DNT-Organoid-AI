#!/usr/bin/env python3
"""Wave 12 Controlled Production Batch Launch Script (GSE222509 Salmon Gene-Summarized Bulk Counts).

Datasets:
  - GSE222509 (6 iPSC-derived neuron GSMs, 1 contrast: Valproic Acid 200 ug/mL 24h vs Vehicle at Day 64;
    Salmon v1.5.2 NumReads aggregated to Ensembl 104 genes and rounded to integer counts).

Calls official execute_governed_batch() -> run_governed_pipeline().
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
    cfg222 = AnalysisRunConfig(
        dataset_id="GSE222509",
        input_path=REPO_ROOT / "data/raw/GSE222509/GSE222509_counttable_justified.txt.gz",
        canonical_metadata=json.loads((REPO_ROOT / "data/metadata/GSE222509_canonical_metadata.json").read_text(encoding="utf-8")),
        output_base_dir=REPO_ROOT / "outputs/runs",
        design_formula="~ condition",
        timeout_seconds=3600,
    )

    plan = BatchExecutionPlan(
        configs=(cfg222,),
        continue_on_failure=True,
        skip_already_passed=True,
        run_preflight=True,
        force_run=False,
        allow_review_required=False,
        approved_datasets=("GSE222509",),
        mock_deseq2_runner=None,
        mock_gsea_runner=None,
        output_base_dir=REPO_ROOT / "outputs/runs",
    )

    report = execute_governed_batch(plan)
    print(f"Batch ID: {report.batch_id} | Passed={report.passed_count} Blocked={report.blocked_count} Failed={report.failed_count} Skipped={report.skipped_count}")


if __name__ == "__main__":
    main()
