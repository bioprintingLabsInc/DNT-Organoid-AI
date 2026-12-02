#!/usr/bin/env python3
"""Wave 11 Controlled Production Batch Launch Script (GSE241071 scRNA-seq Pseudobulk).

Datasets:
  - GSE241071 (9 brain organoid GSMs / 91,485 cells x 19,159 genes, 2 contrasts:
    DEAB 10 uM and Montelukast 18.5 uM vs 0.1% DMSO, Day 20-60)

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
    cfg241 = AnalysisRunConfig(
        dataset_id="GSE241071",
        input_path=REPO_ROOT / "data/raw/GSE241071/GSE241071_raw_umi.h5ad",
        canonical_metadata=json.loads((REPO_ROOT / "data/metadata/GSE241071_canonical_metadata.json").read_text(encoding="utf-8")),
        output_base_dir=REPO_ROOT / "outputs/runs",
        timeout_seconds=7200,
        enable_single_cell_execution=True,
        collision_disposition={
            "decision": "EXCLUDE_COLLIDING_FEATURES",
            "rationale": (
                "GSE241071 raw UMI matrices use HGNC/alias gene symbols (19,159 genes). "
                "Harmonization to Ensembl 112/HGNC deterministically excludes any colliding canonical Ensembl ID groups without summing."
            ),
            "reviewer": "Antigravity Scientific Governance Audit",
            "review_date": "2026-12-02",
        },
    )

    plan = BatchExecutionPlan(
        configs=(cfg241,),
        continue_on_failure=True,
        skip_already_passed=True,
        run_preflight=True,
        force_run=False,
        allow_review_required=False,
        approved_datasets=("GSE241071",),
        mock_deseq2_runner=None,
        mock_gsea_runner=None,
        output_base_dir=REPO_ROOT / "outputs/runs",
    )

    report = execute_governed_batch(plan)
    print(f"Batch ID: {report.batch_id} | Passed={report.passed_count} Blocked={report.blocked_count} Failed={report.failed_count} Skipped={report.skipped_count}")


if __name__ == "__main__":
    main()
