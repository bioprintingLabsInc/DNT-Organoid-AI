#!/usr/bin/env python3
"""Wave 7 Controlled Production Batch Launch Script (GSE187006 - PROCESSED_EXPRESSION_PIPELINE).

Execution Git Commit: 3a0c17b1b51263b3697f93d11042f950b2906e0b
Dataset:
  - GSE187006 (12 GSM samples, 2 donor-stratified VPA 1000 uM vs control contrasts;
    U1M and U2F forebrain organoids; log2(TPM) continuous expression via limma-trend).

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
    r_bin = r"C:/Users/chari/.r/R-4.4.3/bin/x64/Rscript.exe"
    if not Path(r_bin).exists():
        r_bin = "Rscript"

    cfg187 = AnalysisRunConfig(
        dataset_id="GSE187006",
        input_path=REPO_ROOT / "data/raw/GSE187006/GSE187006_Processed_data_justified.tsv.gz",
        canonical_metadata=json.loads((REPO_ROOT / "data/metadata/GSE187006_canonical_metadata.json").read_text(encoding="utf-8")),
        output_base_dir=REPO_ROOT / "outputs/runs",
        r_binary_path=r_bin,
        timeout_seconds=1800,
        enable_processed_execution=True,
    )

    plan = BatchExecutionPlan(
        configs=(cfg187,),
        continue_on_failure=True,
        skip_already_passed=True,
        run_preflight=True,
        force_run=False,
        allow_review_required=False,
        approved_datasets=("GSE187006",),
        mock_deseq2_runner=None,
        mock_gsea_runner=None,
        output_base_dir=REPO_ROOT / "outputs/runs",
    )

    report = execute_governed_batch(plan)
    print(f"Batch ID: {report.batch_id} | Passed={report.passed_count} Blocked={report.blocked_count} Failed={report.failed_count} Skipped={report.skipped_count}")


if __name__ == "__main__":
    main()
