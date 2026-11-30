"""
Official production pipeline runner for GSE335920 real-data analysis.

Invokes the official entry point:
src.pipeline.orchestrator.run_governed_pipeline()

All scientific analyses (QC, Gene Harmonization, Cohort Normalization,
Treatment-Control Contrast Pairing, Bioconductor DESeq2 v1.46.0 in R 4.4.3,
Cross-Study Registry, Co-Response Modules, Pathway GSEA, and Evidence Graphs)
are executed strictly through the official governed pipeline.
"""

from datetime import datetime, timezone
import hashlib
import json
from pathlib import Path
import sys
import time

# Ensure project root is in sys.path
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from src.ingestion.models import Route
from src.pipeline.models import AnalysisRunConfig, StageStatus
from src.pipeline.orchestrator import run_governed_pipeline
from src.pipeline.preflight import run_dataset_preflight, PreflightStatus

from scripts.reconcile_gse335920_metadata import (
    prepare_gse335920_mapping,
    prepare_justified_matrix,
    build_canonical_metadata,
    JUSTIFIED_MATRIX_PATH,
    CANONICAL_META_PATH,
)


def main():
    print("==========================================================================")
    print("OFFICIAL DNT-ORGANOID-AI GOVERNED PIPELINE EXECUTION: GSE335920")
    print("==========================================================================")
    print(f"Timestamp: {datetime.now(timezone.utc).isoformat()}")

    # 1. Prepare mapping and canonical metadata
    print("\n--- 1. PREPARING GSE335920 MAPPING & CANONICAL METADATA ---")
    df_map = prepare_gse335920_mapping()
    
    # 2. Prepare justified count matrix
    print("\n--- 2. PREPARING JUSTIFIED COUNT MATRIX ---")
    sha_just = prepare_justified_matrix(df_map)
    
    # 3. Build canonical metadata
    print("\n--- 3. BUILDING CANONICAL METADATA ---")
    meta_doc = build_canonical_metadata(df_map)

    # 4. Analysis Run Configuration
    config = AnalysisRunConfig(
        dataset_id="GSE335920",
        input_path=JUSTIFIED_MATRIX_PATH,
        canonical_metadata=meta_doc,
        output_base_dir=Path("outputs/runs"),
        force_route=str(Route.BULK_RAW_COUNT_PIPELINE),
        design_formula="~ batch + condition",
        enable_stage8a=True,
        enable_stage8b=True,
        enable_stage8c=True,
        enable_stage8d=True,
        r_binary_path="Rscript",
        timeout_seconds=3600,
    )

    # 5. Preflight Gate Execution
    print("\n--- 4. EXECUTING PREFLIGHT GATE ---")
    preflight_rep = run_dataset_preflight(config)
    print(f"Preflight status:  {preflight_rep.overall_status}")
    print(f"Is executable:     {preflight_rep.is_executable}")
    print(f"Summary:           {preflight_rep.summary_message}")
    if not preflight_rep.is_executable:
        print("PREFLIGHT FAILED. Halting pipeline execution.")
        sys.exit(1)

    # 6. Execute Production Pipeline
    print("\n--- 5. LAUNCHING OFFICIAL GOVERNED PRODUCTION PIPELINE ---")
    t0 = time.time()
    result = run_governed_pipeline(config=config)
    dur = time.time() - t0

    print("\n==========================================================================")
    print("GSE335920 EXECUTION COMPLETED")
    print("==========================================================================")
    print(f"Run ID:                  {result.run_id}")
    print(f"Overall Success:         {result.is_success}")
    print(f"Output Directory:        {result.canonical_output_dir}")
    print(f"Total Duration:          {dur:.2f} seconds ({dur/60:.2f} minutes)")
    
    print("\nStage Execution Summary:")
    for stage_id, rec in result.stage_records.items():
        print(f"  [{rec.status.value:<14}] {stage_id:<25} ({rec.stage_name}) in {rec.duration_seconds:.2f}s")
        if rec.warnings:
            for w in rec.warnings[:2]:
                print(f"      WARNING: {w}")
        if rec.errors:
            for e in rec.errors:
                print(f"      ERROR: {e}")

    print("\nCreated Artifacts:")
    for name, path in result.artifacts.items():
        size = path.stat().st_size if path.exists() else 0
        print(f"  {name:<45} ({size:,} bytes) -> {path.name}")

    return result


if __name__ == "__main__":
    main()
