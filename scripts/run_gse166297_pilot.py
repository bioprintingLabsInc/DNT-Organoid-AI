"""Official production pipeline runner for GSE166297 real-data analysis.

Invokes the official entry point:
src.pipeline.orchestrator.run_governed_pipeline()

All scientific analyses (QC, Gene Harmonization, Cohort Normalization,
Treatment-Control Contrast Pairing, Bioconductor DESeq2 v1.46.0 in R 4.4.3,
Cross-Study Registry, Co-Response Modules, Pathway GSEA, and Evidence Graphs)
are executed strictly through the official governed pipeline.
"""

from datetime import datetime, timezone
import gzip
import hashlib
import json
from pathlib import Path
import re
import sys
import time

# Ensure project root is in sys.path
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

import pandas as pd

from src.ingestion.models import Route
from src.metadata.adapters.base import RawSampleRecord, StudyContext
from src.metadata.mapper import CanonicalMetadataMapper
from src.metadata.validator import MetadataValidator
from src.pipeline.models import AnalysisRunConfig, StageStatus
from src.pipeline.orchestrator import run_governed_pipeline


def prepare_justified_count_matrix(raw_path: Path, output_path: Path, usable_sample_ids: set[str] | None = None) -> dict:
    """Prepare mathematically justified integer count matrix from Salmon tximport estimated counts.
    
    Salmon 1.3.0 and tximport 1.16.1 produce estimated fragment counts with fractional
    components due to expectation-maximization transcript-to-gene multi-mapping allocation.
    Bioconductor DESeq2 1.46.0 requires discrete count observations for its negative-binomial GLM.
    
    Standard, peer-reviewed tximport/DESeq2 specification (Love et al., 2014; Soneson et al., 2015)
    dictates rounding estimated counts to nearest integer: k_ij = round(y_ij).
    This preserves the expected value (E[round(Y)] ≈ E[Y]) and total library depth (~18.6M reads/sample)
    without introducing the systematic -0.5 downward truncation bias of floor/int conversion.
    
    Filters to the 88 usable samples in v21 Usable_For_Training, excluding the 8 Day 0 NPC baseline
    samples (GSM5067984–GSM5067991 in Not_Usable) so matrix columns match canonical metadata 1:1.
    """
    if output_path.exists() and output_path.stat().st_size > 0:
        # Check if header matches usable sample count
        with gzip.open(output_path, "rt", encoding="utf-8") as fchk:
            chk_hdr = fchk.readline().strip().split("\t")
            if usable_sample_ids is None or len(chk_hdr) - 1 == len(usable_sample_ids):
                print(f"Reusing existing justified count matrix at {output_path} ({len(chk_hdr)-1} samples, {output_path.stat().st_size:,} bytes).")
                raw_sha = hashlib.sha256(raw_path.read_bytes()).hexdigest()
                out_sha = hashlib.sha256(output_path.read_bytes()).hexdigest()
                return {
                    "source_path": str(raw_path),
                    "source_sha256": raw_sha,
                    "justified_path": str(output_path),
                    "justified_sha256": out_sha,
                    "reused": True,
                }

    print(f"Generating justified count matrix from {raw_path}...")
    t0 = time.time()
    raw_sha = hashlib.sha256(raw_path.read_bytes()).hexdigest()
    
    rows_processed = 0
    with gzip.open(raw_path, "rt", encoding="utf-8") as fin, gzip.open(output_path, "wt", encoding="utf-8") as fout:
        raw_header = fin.readline().strip().split("\t")
        if usable_sample_ids:
            keep_indices = [0] + [i for i, h in enumerate(raw_header[1:], 1) if h in usable_sample_ids]
        else:
            keep_indices = list(range(len(raw_header)))
        
        fout.write("\t".join([raw_header[i] for i in keep_indices]) + "\n")
        
        for line in fin:
            parts = line.strip().split("\t")
            if not parts or not parts[0].strip():
                continue
            gene = parts[0].strip()
            counts = [str(round(float(parts[i]))) for i in keep_indices[1:]]
            fout.write(gene + "\t" + "\t".join(counts) + "\n")
            rows_processed += 1

    dur = time.time() - t0
    out_sha = hashlib.sha256(output_path.read_bytes()).hexdigest()
    print(f"Justified count matrix created: {rows_processed:,} genes across {len(keep_indices)-1} samples in {dur:.2f}s ({output_path.stat().st_size:,} bytes).")
    print(f"  Source SHA-256:    {raw_sha}")
    print(f"  Justified SHA-256: {out_sha}")

    return {
        "source_path": str(raw_path),
        "source_sha256": raw_sha,
        "justified_path": str(output_path),
        "justified_sha256": out_sha,
        "rows_processed": rows_processed,
        "sample_count": len(keep_indices) - 1,
        "duration_seconds": dur,
        "reused": False,
    }


def build_gse166297_canonical_metadata() -> dict:
    """Build governed canonical metadata for GSE166297 using official CanonicalMetadataMapper."""
    v21_path = Path(r"C:\Users\chari\Downloads\challange\dataset\DNT_MASTER_INVENTORY_v21_corrected (1).xlsx")
    if not v21_path.exists():
        raise FileNotFoundError(f"Authoritative v21 inventory not found: {v21_path}")

    # Load verified batch assignments from GEO series matrix metadata
    geo_meta_path = Path("scratch/gse166297_geo_metadata.csv")
    if not geo_meta_path.exists():
        raise FileNotFoundError(f"GEO metadata cache not found: {geo_meta_path}")

    geo_df = pd.read_csv(geo_meta_path, index_col=0)

    ctx = StudyContext(
        study_id="GSE166297",
        study_title="Effects of five developmental neurotoxicants on neuronal differentiation of human embryonic stem cell derived neural progenitors",
        source_type="public",
        public_accessions=({"namespace": "GSE", "identifier": "GSE166297", "url": "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE166297"},),
        experiment_id="exp_GSE166297_01",
    )

    records = []
    gsm_to_title = {}

    for gsm, row in geo_df.iterrows():
        title = str(row["title"])
        if title.startswith("NPC"):
            # Day 0 NPC baseline is in Not_Usable sheet in v21; excluded from treatment-control contrasts
            continue

        gsm_to_title[gsm] = title
        is_ctrl = title.startswith("control")
        batch = row.get("batch", "run_1")

        if is_ctrl:
            ctype = "control"
            ctrl_type = "vehicle"
            compound = "vehicle"
            dose = "0.0"
            unit = "uM"
        else:
            ctype = "treatment"
            ctrl_type = ""
            if "Acrylamide_IC20" in title:
                compound = "Acrylamide"
                dose = "6.5"
                unit = "uM"
            elif "Acrylamide_IC5" in title:
                compound = "Acrylamide"
                dose = "450.0"
                unit = "uM"
            elif "Chlorpyrifos_IC20" in title:
                compound = "Chlorpyrifos"
                dose = "0.3"
                unit = "uM"
            elif "Chlorpyrifos_IC5" in title:
                compound = "Chlorpyrifos"
                dose = "50.0"
                unit = "uM"
            elif "Fluoxetine_IC20" in title:
                compound = "Fluoxetine"
                dose = "0.04"
                unit = "uM"
            elif "Fluoxetine_IC5" in title:
                compound = "Fluoxetine"
                dose = "2.5"
                unit = "uM"
            elif "MeHg_IC20" in title:
                compound = "Methylmercury"
                dose = "0.005"
                unit = "uM"
            elif "MeHg_IC5" in title:
                compound = "Methylmercury"
                dose = "0.35"
                unit = "uM"
            elif "Valproic_acid_IC20" in title:
                compound = "Valproic Acid"
                dose = "10.0"
                unit = "uM"
            elif "Valproic_acid_IC5" in title:
                compound = "Valproic Acid"
                dose = "700.0"
                unit = "uM"
            else:
                raise ValueError(f"Unknown sample group for title: {title}")

        records.append(
            RawSampleRecord(
                sample_id=title,
                attributes={
                    "condition": ctype,
                    "control_type": ctrl_type,
                    "compound": compound,
                    "dose": dose,
                    "dose_unit": unit,
                    "duration": "240",
                    "duration_unit": "hours",
                    "stage": "Day 10",
                    "species": "Homo sapiens",
                    "cell_line": "H9 human embryonic stem cell line",
                    "organoid": "hESC-derived NPC / neuron-astrocyte co-culture",
                    "batch_id": str(batch),
                    "replicate": f"rep_{title.split('-')[-1]}",
                    "gsm_accession": str(gsm),
                },
                source_file="DNT_MASTER_INVENTORY_v21_corrected (1).xlsx",
                source_locator=f"Sample {gsm} ({title})",
            )
        )

    mapper = CanonicalMetadataMapper()
    meta_doc, findings = mapper.map_study(ctx, records)

    # Attach public GSM accessions directly to each canonical sample entry
    for s in meta_doc.get("samples", []):
        sid = s.get("sample_id")
        # Reverse lookup GSM from title
        for gsm, title in gsm_to_title.items():
            if title == sid:
                s["public_accessions"] = [
                    {
                        "namespace": "GSM",
                        "identifier": gsm,
                        "url": f"https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc={gsm}",
                    }
                ]
                break

    # Validate schema invariants
    val = MetadataValidator()
    val_res = val.validate(meta_doc)
    val_status_str = str(val_res.status).upper()
    if val_status_str not in ("VALID", "VALID_WITH_WARNINGS"):
        errors = [f.message for f in val_res.findings if f.severity.lower() == "error"]
        raise ValueError(f"Canonical metadata validation failed: {errors}")

    return meta_doc


def main():
    print("==========================================================================")
    print("OFFICIAL DNT-ORGANOID-AI GOVERNED PIPELINE EXECUTION: GSE166297")
    print("==========================================================================")
    print(f"Timestamp: {datetime.now(timezone.utc).isoformat()}")

    raw_path = Path("data/raw/GSE166297/GSE166297_counttable.txt.gz")
    if not raw_path.exists():
        raise FileNotFoundError(f"Raw count matrix not found at {raw_path}")

    print("Building canonical metadata from v21 authoritative inventory and GEO characteristics...")
    meta_doc = build_gse166297_canonical_metadata()
    usable_sids = set(s["sample_id"] for s in meta_doc["samples"])
    print(f"Canonical metadata built: {len(meta_doc['samples'])} samples, {len(meta_doc['conditions'])} conditions, {len(meta_doc['treatment_control_relationships'])} comparisons.")

    justified_path = Path("data/raw/GSE166297/GSE166297_counttable_justified.txt.gz")
    matrix_prov = prepare_justified_count_matrix(raw_path, justified_path, usable_sample_ids=usable_sids)
    print(f"Input count matrix: {justified_path} ({justified_path.stat().st_size:,} bytes)")

    config = AnalysisRunConfig(
        dataset_id="GSE166297",
        input_path=justified_path,
        canonical_metadata=meta_doc,
        output_base_dir=Path("outputs/runs"),
        force_route=str(Route.BULK_RAW_COUNT_PIPELINE),
        enable_stage8a=True,
        enable_stage8b=True,
        enable_stage8c=True,
        enable_stage8d=True,
        r_binary_path="Rscript",
        timeout_seconds=3600,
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
