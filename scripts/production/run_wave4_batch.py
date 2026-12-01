#!/usr/bin/env python3
"""Wave 4 Controlled Production Batch Launch Script.

Execution Git Commit: dc2f763dc6b0817e9b0a55f67e609126026f6cc9
Datasets:
  - GSE275931 (6 samples, 1 contrast; PASSED: RUN_20261201_192039_GSE275931_49f470c7)
  - GSE304103 (64 samples, 12 contrasts; PASSED: RUN_20261201_192631_GSE304103_f42cdbf0)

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
    cfg275 = AnalysisRunConfig(
        dataset_id="GSE275931",
        input_path=REPO_ROOT / "data/raw/GSE275931/GSE275931_counttable_justified.txt.gz",
        canonical_metadata=json.loads((REPO_ROOT / "data/metadata/GSE275931_canonical_metadata.json").read_text(encoding="utf-8")),
        output_base_dir=REPO_ROOT / "outputs/runs",
        design_formula="~ condition",
        timeout_seconds=1800,
        collision_disposition={
            "decision": "EXCLUDE_COLLIDING_FEATURES",
            "rationale": (
                "GSE275931 author-supplied per-sample count files use HGNC/alias gene symbols (26,490 rows). "
                "Harmonization to Ensembl 112/HGNC 2026-09-24 yields 24,554 mapped rows, of which 69 canonical "
                "Ensembl IDs collide due to historical alias/ORF or sense/antisense symbols. Per normalizer policy, "
                "all 69 colliding groups are deterministically excluded without summing, retaining 99.44% of mapped genes."
            ),
            "reviewer": "Antigravity Scientific Governance Audit",
            "review_date": "2026-12-01",
        },
    )

    cfg304 = AnalysisRunConfig(
        dataset_id="GSE304103",
        input_path=REPO_ROOT / "data/raw/GSE304103/GSE304103_counttable_justified.txt.gz",
        canonical_metadata=json.loads((REPO_ROOT / "data/metadata/GSE304103_canonical_metadata.json").read_text(encoding="utf-8")),
        output_base_dir=REPO_ROOT / "outputs/runs",
        design_formula="~ condition",
        timeout_seconds=5400,
    )

    plan = BatchExecutionPlan(
        configs=(cfg275, cfg304),
        continue_on_failure=True,
        skip_already_passed=True,
        run_preflight=True,
        force_run=False,
        allow_review_required=False,
        mock_deseq2_runner=None,
        mock_gsea_runner=None,
        output_base_dir=REPO_ROOT / "outputs/runs",
    )

    report = execute_governed_batch(plan)
    print(f"Batch ID: {report.batch_id} | Passed={report.passed_count} Blocked={report.blocked_count} Failed={report.failed_count} Skipped={report.skipped_count}")


if __name__ == "__main__":
    main()
