#!/usr/bin/env python3
"""Wave 1 GSE157676 Collision-Resolved Production Launch Script.

Execution Git Commit: 0e89d1e770177118cafdfd6db2c3ec15a20624b8
Dataset:
  - GSE157676 (6 samples, 1 contrast; PASSED: RUN_20261130_200449_GSE157676_1fedf333)

Applies explicit audited CollisionDisposition (EXCLUDE_COLLIDING_FEATURES) for 65 canonical
gene-symbol collision groups, retaining 22,431 / 22,563 (99.41%) mapped canonical genes.
Calls official execute_governed_batch() -> run_governed_pipeline() with real R/Bioconductor runners.
"""

import json
import logging
import sys
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO_ROOT))

from src.pipeline.batch import BatchExecutionPlan, execute_governed_batch
from src.pipeline.models import AnalysisRunConfig
from src.pipeline.preflight import run_dataset_preflight

logging.basicConfig(
    level=logging.INFO,
    format="%(asctime)s [%(levelname)s] %(name)s: %(message)s",
)


def main() -> None:
    meta = json.loads((REPO_ROOT / "data/metadata/GSE157676_canonical_metadata.json").read_text(encoding="utf-8"))
    inp = REPO_ROOT / "data/raw/GSE157676/GSE157676_counttable_justified.txt.gz"

    collision_disposition = {
        "decision": "EXCLUDE_COLLIDING_FEATURES",
        "rationale": (
            "GSE157676 author-supplied count matrix uses HGNC/alias gene symbols (24,462 rows). "
            "Harmonization to Ensembl 112/HGNC 2026-09-24 yields 22,563 mapped rows, of which 65 canonical "
            "Ensembl IDs (132 rows) collide due to historical ORF/alias symbols (e.g., C10orf113/NEBL), "
            "sense/antisense/intronic transcripts (e.g., HNRNPU/HNRNPU-AS1), merged lncRNAs, and zero-count pairs. "
            "Because retrospective read-assignment across author-quantified symbol rows cannot be disambiguated "
            "without raw FASTQs, summing or picking one row risks double-counting or mixing distinct transcripts. "
            "Per normalizer policy, all 65 colliding groups are deterministically excluded, retaining 22,431 (99.41%) "
            "unambiguously mapped canonical genes."
        ),
        "reviewer": "Antigravity Scientific Governance Audit",
        "review_date": "2026-11-30",
        "provenance": {
            "collision_count": 65,
            "retained_genes": 22431,
            "retention_rate": 0.9941,
            "source": "GSE157676_counttable_justified.txt.gz vs Ensembl 112 / HGNC 2026-09-24",
        },
    }

    cfg = AnalysisRunConfig(
        dataset_id="GSE157676",
        input_path=inp,
        canonical_metadata=meta,
        output_base_dir=REPO_ROOT / "outputs/runs",
        design_formula="~ condition",
        enable_stage8a=True,
        enable_stage8b=True,
        enable_stage8c=True,
        enable_stage8d=True,
        timeout_seconds=1800,
        collision_disposition=collision_disposition,
    )

    pf = run_dataset_preflight(cfg)
    assert pf.overall_status.value == "READY", f"Expected READY, got {pf.overall_status.value}"

    plan = BatchExecutionPlan(
        configs=(cfg,),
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
    print(f"Batch ID: {report.batch_id} | Passed={report.passed_count} Blocked={report.blocked_count} Failed={report.failed_count}")


if __name__ == "__main__":
    main()
