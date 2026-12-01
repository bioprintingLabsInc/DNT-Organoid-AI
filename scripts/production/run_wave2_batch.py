#!/usr/bin/env python3
"""Wave 2 Controlled Production Batch Launch Script.

Execution Git Commit: 0e89d1e770177118cafdfd6db2c3ec15a20624b8
Datasets:
  - GSE232669 (9 samples, 2 contrasts; PASSED: RUN_20261201_163906_GSE232669_d99c3eae)
  - GSE324518 (12 samples, 3 contrasts; PASSED: RUN_20261201_165827_GSE324518_5f08fb57)
  - GSE315127 (24 samples, 9 donor-stratified contrasts; PASSED: RUN_20261201_171200_GSE315127_d926c7cd)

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
    cfg232 = AnalysisRunConfig(
        dataset_id="GSE232669",
        input_path=REPO_ROOT / "data/raw/GSE232669/GSE232669_counttable_justified.txt.gz",
        canonical_metadata=json.loads((REPO_ROOT / "data/metadata/GSE232669_canonical_metadata.json").read_text(encoding="utf-8")),
        output_base_dir=REPO_ROOT / "outputs/runs",
        design_formula="~ condition",
        timeout_seconds=1800,
    )

    cfg324 = AnalysisRunConfig(
        dataset_id="GSE324518",
        input_path=REPO_ROOT / "data/raw/GSE324518/GSE324518_counttable_justified.txt.gz",
        canonical_metadata=json.loads((REPO_ROOT / "data/metadata/GSE324518_canonical_metadata.json").read_text(encoding="utf-8")),
        output_base_dir=REPO_ROOT / "outputs/runs",
        design_formula="~ condition",
        timeout_seconds=1800,
    )

    cfg315 = AnalysisRunConfig(
        dataset_id="GSE315127",
        input_path=REPO_ROOT / "data/raw/GSE315127/GSE315127_counttable_justified.txt.gz",
        canonical_metadata=json.loads((REPO_ROOT / "data/metadata/GSE315127_canonical_metadata.json").read_text(encoding="utf-8")),
        output_base_dir=REPO_ROOT / "outputs/runs",
        design_formula="~ condition",
        timeout_seconds=3600,
        collision_disposition={
            "decision": "EXCLUDE_COLLIDING_FEATURES",
            "rationale": (
                "GSE315127 author-supplied count matrix uses HGNC/alias gene symbols (25,370 rows). "
                "Harmonization to Ensembl 112/HGNC 2026-09-24 yields 23,569 mapped rows, of which 61 canonical "
                "Ensembl IDs collide due to historical alias/ORF or sense/antisense symbols. Per normalizer policy, "
                "all 61 colliding groups are deterministically excluded without summing, retaining 99.48% of mapped genes."
            ),
            "reviewer": "Antigravity Scientific Governance Audit",
            "review_date": "2026-12-01",
        },
    )

    plan = BatchExecutionPlan(
        configs=(cfg232, cfg324, cfg315),
        continue_on_failure=True,
        skip_already_passed=True,
        run_preflight=True,
        force_run=False,
        allow_review_required=False,
        approved_datasets=("GSE315127",),
        mock_deseq2_runner=None,
        mock_gsea_runner=None,
        output_base_dir=REPO_ROOT / "outputs/runs",
    )

    report = execute_governed_batch(plan)
    print(f"Batch ID: {report.batch_id} | Passed={report.passed_count} Blocked={report.blocked_count} Failed={report.failed_count} Skipped={report.skipped_count}")


if __name__ == "__main__":
    main()
