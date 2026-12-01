#!/usr/bin/env python3
"""Wave 5 Controlled Production Batch Launch Script (GSE171566).

Execution Git Commit: 58f5c578cca3cb01af4ff457dd4a8a6364e37827
Dataset:
  - GSE171566 (158 samples, 30 donor- and timepoint-stratified contrasts across 3 donors:
    E3381-1, E3361-1, 3391B; FNP Acute 48h, FNP Chronic 15d, ORG Chronic 50d;
    PASSED: RUN_20261201_203912_GSE171566_de1bd9b3).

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
    cfg171 = AnalysisRunConfig(
        dataset_id="GSE171566",
        input_path=REPO_ROOT / "data/raw/GSE171566/GSE171566_counttable_justified.txt.gz",
        canonical_metadata=json.loads((REPO_ROOT / "data/metadata/GSE171566_canonical_metadata.json").read_text(encoding="utf-8")),
        output_base_dir=REPO_ROOT / "outputs/runs",
        design_formula="~ condition",
        timeout_seconds=7200,
        collision_disposition={
            "decision": "EXCLUDE_COLLIDING_FEATURES",
            "rationale": (
                "GSE171566 author-supplied count matrix uses HGNC/alias gene symbols (26,300 rows, expected counts "
                "rounded to nearest integer). Harmonization to Ensembl 112/HGNC 2026-09-24 yields 24,316 mapped rows, "
                "of which 72 canonical Ensembl IDs collide due to historical alias/ORF or sense/antisense symbols. "
                "Per normalizer policy, all 72 colliding groups are deterministically excluded without summing, "
                "retaining 99.41% of mapped genes."
            ),
            "reviewer": "Antigravity Scientific Governance Audit",
            "review_date": "2026-12-01",
        },
    )

    plan = BatchExecutionPlan(
        configs=(cfg171,),
        continue_on_failure=True,
        skip_already_passed=True,
        run_preflight=True,
        force_run=False,
        allow_review_required=False,
        approved_datasets=("GSE171566",),
        mock_deseq2_runner=None,
        mock_gsea_runner=None,
        output_base_dir=REPO_ROOT / "outputs/runs",
    )

    report = execute_governed_batch(plan)
    print(f"Batch ID: {report.batch_id} | Passed={report.passed_count} Blocked={report.blocked_count} Failed={report.failed_count} Skipped={report.skipped_count}")


if __name__ == "__main__":
    main()
