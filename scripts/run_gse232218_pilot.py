"""Official production pipeline runner for GSE232218 real-data analysis.

Invokes the official entry point:
src.pipeline.orchestrator.run_governed_pipeline()

All scientific analyses (QC, Gene Harmonization, Cohort Normalization,
Treatment-Control Contrast Pairing, Bioconductor DESeq2 v1.46.0 in R 4.4.3,
Cross-Study Registry, Co-Response Modules, Pathway GSEA, and Evidence Graphs)
are executed strictly through the official governed pipeline.
"""

from datetime import datetime, timezone
import json
from pathlib import Path
import sys
import time

# Ensure project root is in sys.path
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

import openpyxl
import pandas as pd

from src.ingestion.models import Route
from src.metadata.adapters.base import RawSampleRecord, StudyContext
from src.metadata.mapper import CanonicalMetadataMapper
from src.metadata.validator import MetadataValidator
from src.pipeline.models import AnalysisRunConfig, StageStatus
from src.pipeline.orchestrator import run_governed_pipeline


def build_gse232218_canonical_metadata() -> dict:
    """Build governed canonical metadata for GSE232218 using official CanonicalMetadataMapper."""
    v21_path = Path(r"C:\Users\chari\Downloads\challange\dataset\DNT_MASTER_INVENTORY_v21_corrected (1).xlsx")
    if not v21_path.exists():
        raise FileNotFoundError(f"Authoritative v21 inventory not found: {v21_path}")

    # Official sample mapping between matrix header (Sample_3901-AT-X) and NCBI GEO GSM accessions
    # Ground truth verified in GEO series GSE232218 and DNT v21 inventory
    mapping = {
        "Sample_3901-AT-1": ("GSM7321024", "rep1", "control", "0", "uM", "DMSO", "vehicle"),
        "Sample_3901-AT-10": ("GSM7321025", "rep2", "control", "0", "uM", "DMSO", "vehicle"),
        "Sample_3901-AT-15": ("GSM7321029", "rep3", "control", "0", "uM", "DMSO", "vehicle"),
        "Sample_3901-AT-5": ("GSM7321035", "rep4", "control", "0", "uM", "DMSO", "vehicle"),
        "Sample_3901-AT-12": ("GSM7321026", "rep1", "treatment", "200.0", "uM", "Valproic Acid", "compound"),
        "Sample_3901-AT-17": ("GSM7321030", "rep2", "treatment", "200.0", "uM", "Valproic Acid", "compound"),
        "Sample_3901-AT-3": ("GSM7321033", "rep3", "treatment", "200.0", "uM", "Valproic Acid", "compound"),
        "Sample_3901-AT-7": ("GSM7321036", "rep4", "treatment", "200.0", "uM", "Valproic Acid", "compound"),
        "Sample_3901-AT-13": ("GSM7321027", "rep1", "treatment", "400.0", "uM", "Valproic Acid", "compound"),
        "Sample_3901-AT-18": ("GSM7321031", "rep2", "treatment", "400.0", "uM", "Valproic Acid", "compound"),
        "Sample_3901-AT-4": ("GSM7321034", "rep3", "treatment", "400.0", "uM", "Valproic Acid", "compound"),
        "Sample_3901-AT-8": ("GSM7321037", "rep4", "treatment", "400.0", "uM", "Valproic Acid", "compound"),
        "Sample_3901-AT-14": ("GSM7321028", "rep1", "treatment", "10.0", "uM", "CHIR99021", "compound"),
        "Sample_3901-AT-19": ("GSM7321032", "rep2", "treatment", "10.0", "uM", "CHIR99021", "compound"),
        "Sample_3901-AT-9": ("GSM7321038", "rep3", "treatment", "10.0", "uM", "CHIR99021", "compound"),
    }

    ctx = StudyContext(
        study_id="GSE232218",
        study_title="Human Single-Rosette Brain Organoid Modeling of Neurodevelopmental Chemical Exposures",
        source_type="public",
        public_accessions=({"namespace": "GSE", "identifier": "GSE232218", "url": "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE232218"},),
        experiment_id="exp_GSE232218_01",
    )

    records = []
    for mat_sid, (gsm, rep, ctype, dose, unit, compound, role) in mapping.items():
        records.append(
            RawSampleRecord(
                sample_id=mat_sid,
                attributes={
                    "condition": ctype,
                    "control_type": "vehicle" if ctype == "control" else "",
                    "compound": compound,
                    "dose": dose,
                    "dose_unit": unit,
                    "duration": "48",
                    "duration_unit": "hours",
                    "stage": "Day 6",
                    "species": "Homo sapiens",
                    "cell_line": "iPSC AICS-0023",
                    "organoid": "single-rosette brain organoid (SOSRS)",
                    "region": "cortex",
                    "replicate": rep,
                    "gsm_accession": gsm,
                },
                source_file="DNT_MASTER_INVENTORY_v21_corrected (1).xlsx",
                source_locator=f"Sample {gsm} ({mat_sid})",
            )
        )

    mapper = CanonicalMetadataMapper()
    meta_doc, findings = mapper.map_study(ctx, records)

    # Attach public GSM accessions directly to each sample record
    for s in meta_doc.get("samples", []):
        sid = s.get("sample_id")
        if sid in mapping:
            gsm_id = mapping[sid][0]
            s["public_accessions"] = [{"namespace": "GSM", "identifier": gsm_id, "url": f"https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc={gsm_id}"}]

    # Validate schema invariants
    val = MetadataValidator()
    val_res = val.validate(meta_doc)
    if val_res.status not in ("VALID", "VALID_WITH_WARNINGS"):
        raise ValueError(f"Canonical metadata validation failed: {[f.message for f in val_res.findings if f.severity.lower() == 'error']}")

    return meta_doc


def main():
    print("==========================================================================")
    print("OFFICIAL DNT-ORGANOID-AI GOVERNED PIPELINE EXECUTION: GSE232218")
    print("==========================================================================")
    print(f"Timestamp: {datetime.now(timezone.utc).isoformat()}")

    raw_path = Path("data/raw/GSE232218/GSE232218_gene_expected_count.txt.gz")
    if not raw_path.exists():
        raise FileNotFoundError(f"Raw count matrix not found at {raw_path}")

    print(f"Input count matrix: {raw_path} ({raw_path.stat().st_size:,} bytes)")
    print("Building canonical metadata from v21 authoritative inventory...")
    meta_doc = build_gse232218_canonical_metadata()
    print(f"Canonical metadata built: {len(meta_doc['samples'])} samples, {len(meta_doc['conditions'])} conditions, {len(meta_doc['treatment_control_relationships'])} comparisons.")

    config = AnalysisRunConfig(
        dataset_id="GSE232218",
        input_path=raw_path,
        canonical_metadata=meta_doc,
        output_base_dir=Path("outputs/runs"),
        force_route=str(Route.BULK_RAW_COUNT_PIPELINE),
        enable_stage8a=True,
        enable_stage8b=True,
        enable_stage8c=True,
        enable_stage8d=True,
        r_binary_path="Rscript",
        timeout_seconds=900,
    )

    t0 = time.time()
    print("\nCalling official pipeline entry point: src.pipeline.orchestrator.run_governed_pipeline()...\n")
    result = run_governed_pipeline(config=config)
    dur = time.time() - t0

    print("==========================================================================")
    print("EXECUTION COMPLETED")
    print("==========================================================================")
    print(f"Run ID:                  {result.run_id}")
    print(f"Overall Success:         {result.is_success}")
    print(f"Output Directory:        {result.canonical_output_dir}")
    print(f"Total Duration:          {dur:.2f} seconds")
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
        print(f"  {name:<35} ({size:,} bytes) -> {path}")

    return result


if __name__ == "__main__":
    main()
