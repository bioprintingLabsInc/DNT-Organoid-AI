#!/usr/bin/env python3
"""Wave 13 Controlled Production Batch Launch Script (GSE63935 Processed Expression / limma-trend).

Datasets:
  - GSE63935 (284 H1 hESC-derived 3D neural construct GSMs, 132 comparisons across 66 chemicals x Day 16/21;
    log2(TPM+1) processed expression executed through limma-trend).

Calls official execute_governed_batch() -> run_governed_pipeline() -> dispatch_route_execution().
"""

import json
import logging
import sys
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO_ROOT))

from src.pipeline.models import AnalysisRunConfig
from src.pipeline.orchestrator import run_governed_pipeline

logging.basicConfig(
    level=logging.INFO,
    format="%(asctime)s [%(levelname)s] %(name)s: %(message)s",
)


def main() -> None:
    cfg639 = AnalysisRunConfig(
        dataset_id="GSE63935",
        input_path=REPO_ROOT / "data/raw/GSE63935/GSE63935_log2tpm_matrix.tsv.gz",
        canonical_metadata=json.loads((REPO_ROOT / "data/metadata/GSE63935_canonical_metadata.json").read_text(encoding="utf-8")),
        output_base_dir=REPO_ROOT / "outputs/runs",
        timeout_seconds=1800,
        enable_processed_execution=True,
        enable_stage8a=True,
        enable_stage8b=True,
        enable_stage8c=True,
        enable_stage8d=True,
        collision_disposition={
            "decision": "EXCLUDE_COLLIDING_FEATURES",
            "rationale": (
                "GSE63935 author-supplied RSEM TPM matrices (Dataset S3/S7/S8) use HGNC/alias gene symbols (19,084 genes). "
                "Harmonization to Ensembl 112/HGNC deterministically excludes any colliding canonical Ensembl ID groups without summing."
            ),
            "reviewer": "Antigravity Scientific Governance Audit",
            "review_date": "2026-12-07",
        },
    )

    res = run_governed_pipeline(cfg639)
    print(f"Run ID: {res.run_id} | Overall={res.manifest.overall_status} | Dir={res.canonical_output_dir}")


if __name__ == "__main__":
    main()
