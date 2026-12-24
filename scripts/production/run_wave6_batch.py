#!/usr/bin/env python3
"""Wave 6 Controlled Production Batch Launch Script (GSE213302).

Dataset:
  - GSE213302 (42 H9-derived human neural stem cell samples, 20 chemical-vs-DMSO contrasts;
    8-day / 192h exposure; RSEM expected counts rounded to nearest integer).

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
    cfg213 = AnalysisRunConfig(
        dataset_id="GSE213302",
        input_path=REPO_ROOT / "data/raw/GSE213302/GSE213302_counttable_justified.txt.gz",
        canonical_metadata=json.loads((REPO_ROOT / "data/metadata/GSE213302_canonical_metadata.json").read_text(encoding="utf-8")),
        output_base_dir=REPO_ROOT / "outputs/runs",
        design_formula="~ condition",
        timeout_seconds=7200,
        collision_disposition={
            "decision": "EXCLUDE_COLLIDING_FEATURES",
            "rationale": (
                "GSE213302 author-supplied count matrix (NSC_core_table_gene.xls.gz) uses HGNC/alias gene symbols "
                "(18,997 rows, RSEM expected counts rounded to nearest integer). Harmonization to Ensembl 112/HGNC "
                "2026-09-24 deterministically excludes any colliding canonical Ensembl ID groups without summing, "
                "preserving >99% of mapped genes."
            ),
            "reviewer": "Antigravity Scientific Governance Audit",
            "review_date": "2026-12-01",
        },
    )

    plan = BatchExecutionPlan(
        configs=(cfg213,),
        continue_on_failure=True,
        skip_already_passed=True,
        run_preflight=True,
        force_run=False,
        allow_review_required=False,
        approved_datasets=("GSE213302",),
        mock_deseq2_runner=None,
        mock_gsea_runner=None,
        output_base_dir=REPO_ROOT / "outputs/runs",
    )

    report = execute_governed_batch(plan)
    print(f"Batch ID: {report.batch_id} | Passed={report.passed_count} Blocked={report.blocked_count} Failed={report.failed_count} Skipped={report.skipped_count}")


if __name__ == "__main__":
    main()
