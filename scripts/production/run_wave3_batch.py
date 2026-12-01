#!/usr/bin/env python3
"""Wave 3 Controlled Production Batch Launch Script.

Execution Git Commit: 797f0fe2150bbceb22d1d7d53e2db3923a5c6e5a
Datasets:
  - GSE234766 (12 samples, 2 donor-stratified contrasts; PASSED: RUN_20261201_175845_GSE234766_bf7087a4)
  - GSE234767 (18 samples, 4 arm-stratified contrasts; PASSED: RUN_20261201_180953_GSE234767_c7be6e34)
  - GSE348515 (108 samples, 4 dose-vs-control contrasts; PASSED: RUN_20261201_183130_GSE348515_4fbbc616)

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


def make_rudibaugh_collision_disp(gse: str) -> dict:
    return {
        "decision": "EXCLUDE_COLLIDING_FEATURES",
        "rationale": (
            f"{gse} author-supplied count matrix uses HGNC/alias gene symbols (53,825 rows after dropping "
            "28 Excel-date-corrupted rows). Harmonization to Ensembl 112/HGNC 2026-09-24 yields 36,029 mapped rows, "
            "of which 83 canonical Ensembl IDs collide due to historical alias/ORF or sense/antisense symbols. "
            "Per normalizer policy, all 83 colliding groups are deterministically excluded without summing, "
            "retaining 99.54% of mapped genes."
        ),
        "reviewer": "Antigravity Scientific Governance Audit",
        "review_date": "2026-12-01",
    }


def main() -> None:
    cfg66 = AnalysisRunConfig(
        dataset_id="GSE234766",
        input_path=REPO_ROOT / "data/raw/GSE234766/GSE234766_counttable_justified.txt.gz",
        canonical_metadata=json.loads((REPO_ROOT / "data/metadata/GSE234766_canonical_metadata.json").read_text(encoding="utf-8")),
        output_base_dir=REPO_ROOT / "outputs/runs",
        design_formula="~ condition",
        timeout_seconds=1800,
        collision_disposition=make_rudibaugh_collision_disp("GSE234766"),
    )

    cfg67 = AnalysisRunConfig(
        dataset_id="GSE234767",
        input_path=REPO_ROOT / "data/raw/GSE234767/GSE234767_counttable_justified.txt.gz",
        canonical_metadata=json.loads((REPO_ROOT / "data/metadata/GSE234767_canonical_metadata.json").read_text(encoding="utf-8")),
        output_base_dir=REPO_ROOT / "outputs/runs",
        design_formula="~ condition",
        timeout_seconds=1800,
        collision_disposition=make_rudibaugh_collision_disp("GSE234767"),
    )

    cfg348 = AnalysisRunConfig(
        dataset_id="GSE348515",
        input_path=REPO_ROOT / "data/raw/GSE348515/GSE348515_counttable_justified.txt.gz",
        canonical_metadata=json.loads((REPO_ROOT / "data/metadata/GSE348515_canonical_metadata.json").read_text(encoding="utf-8")),
        output_base_dir=REPO_ROOT / "outputs/runs",
        design_formula="~ condition",
        timeout_seconds=3600,
    )

    plan = BatchExecutionPlan(
        configs=(cfg66, cfg67, cfg348),
        continue_on_failure=True,
        skip_already_passed=True,
        run_preflight=True,
        force_run=False,
        allow_review_required=False,
        approved_datasets=("GSE234766",),
        mock_deseq2_runner=None,
        mock_gsea_runner=None,
        output_base_dir=REPO_ROOT / "outputs/runs",
    )

    report = execute_governed_batch(plan)
    print(f"Batch ID: {report.batch_id} | Passed={report.passed_count} Blocked={report.blocked_count} Failed={report.failed_count} Skipped={report.skipped_count}")


if __name__ == "__main__":
    main()
