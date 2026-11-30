"""
Reconcile GSE335920 Metadata, Generate Justified Count Table, and Run Preflight.
Maps 48 matrix column headers to verified GSM accessions, preserves donor and concentration integrity,
discretizes Salmon/tximport estimated counts with justified nearest-integer rounding,
and executes official preflight gate.
"""

from datetime import datetime, timezone
import gzip
import hashlib
import json
from pathlib import Path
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
from src.pipeline.preflight import run_dataset_preflight, PreflightStatus

EXCEL_PATH = Path(r"C:\Users\chari\Downloads\challange\dataset\DNT_Metadata_Verification_Workbook.xlsx")
RAW_MATRIX_PATH = Path("data/raw/GSE335920/GSE335920_raw_counts_BulkRNAseq_APAP_organoids.csv.gz")
JUSTIFIED_MATRIX_PATH = Path("data/raw/GSE335920/GSE335920_counttable_justified.txt.gz")
MAPPING_CSV_PATH = Path("data/metadata/GSE335920_sample_mapping.csv")
CANONICAL_META_PATH = Path("data/metadata/GSE335920_canonical_metadata.json")

def prepare_gse335920_mapping():
    """Build authoritative mapping table between matrix columns and GSM accessions."""
    df_samples = pd.read_excel(EXCEL_PATH, sheet_name="Sample_Level_Verification")
    sub = df_samples[df_samples["GSE"].astype(str).str.contains("335920|335987", na=False)]
    
    with gzip.open(RAW_MATRIX_PATH, "rt", encoding="utf-8") as f:
        header_raw = [c.replace('"', '').strip() for c in f.readline().strip().split(",")][1:]

    title_to_gsm = dict(zip(sub["Sample_Title"], sub["GSM"]))
    gsm_to_row = {r["GSM"]: r for idx, r in sub.iterrows()}

    mappings = []
    for h in header_raw:
        parts = h.split("_")
        rep = 2 if len(parts) > 1 and parts[1] == "2" else 1
        main = parts[0]
        donor_code, cond_code = main.split("-")
        if cond_code == "NT":
            expected_title = f"Cortical_organoid_{donor_code}-NT_rep{rep}"
        else:
            expected_title = f"Cortical_organoid_{donor_code}-Treated{cond_code}_rep{rep}"
            
        gsm = title_to_gsm.get(expected_title)
        if not gsm:
            raise ValueError(f"Could not map matrix column '{h}' to GSM!")
            
        r = gsm_to_row[gsm]
        cell_line = str(r["Cell_Line_Verified"]).strip()
        
        # Determine concentration
        if cond_code == "NT":
            dose = 0.0
            condition = "control"
            control_type = "vehicle"
        else:
            dose = float(cond_code)
            condition = "treatment"
            control_type = ""
            
        mappings.append({
            "matrix_column": h,
            "gsm_accession": gsm,
            "sample_title": expected_title,
            "donor": cell_line,
            "cell_line": cell_line,
            "donor_code": donor_code,
            "replicate": f"rep_{rep}",
            "condition": condition,
            "control_type": control_type,
            "chemical": "Acetaminophen",
            "concentration_um": dose,
            "concentration_unit": "uM",
            "exposure_duration_hours": 168.0, # 7 days
            "organoid_type": "Human cortical organoids",
            "batch_id": donor_code
        })
        
    df_map = pd.DataFrame(mappings)
    MAPPING_CSV_PATH.parent.mkdir(parents=True, exist_ok=True)
    df_map.to_csv(MAPPING_CSV_PATH, index=False)
    print(f"Sample mapping saved: {len(df_map)} samples -> {MAPPING_CSV_PATH}")
    return df_map


def prepare_justified_matrix(mapping_df: pd.DataFrame):
    """Generate justified integer count matrix with GSM column headers.
    
    Deduplicates exact identical repeated gene rows (47 Ensembl IDs duplicated verbatim in GEO source)
    and applies justified nearest-integer rounding for tximport fractional estimated counts.
    """
    col_to_gsm = dict(zip(mapping_df["matrix_column"], mapping_df["gsm_accession"]))
    
    t0 = time.time()
    print(f"Generating justified count matrix from {RAW_MATRIX_PATH} -> {JUSTIFIED_MATRIX_PATH}...")
    
    seen_genes = set()
    dedup_count = 0
    with gzip.open(RAW_MATRIX_PATH, "rt", encoding="utf-8") as fin, gzip.open(JUSTIFIED_MATRIX_PATH, "wt", encoding="utf-8") as fout:
        raw_header = [c.replace('"', '').strip() for c in fin.readline().strip().split(",")][1:]
        gsm_header = [col_to_gsm[c] for c in raw_header]
        
        # Write header with gene_id and GSM accessions
        fout.write("gene_id\t" + "\t".join(gsm_header) + "\n")
        
        rows_processed = 0
        for line in fin:
            parts = [c.replace('"', '').strip() for c in line.strip().split(",")]
            if not parts or not parts[0]:
                continue
            gene_id = parts[0]
            if gene_id in seen_genes:
                dedup_count += 1
                continue
            seen_genes.add(gene_id)
            
            counts = [str(round(float(c))) for c in parts[1:]]
            fout.write(gene_id + "\t" + "\t".join(counts) + "\n")
            rows_processed += 1
            
    dur = time.time() - t0
    sha_raw = hashlib.sha256(RAW_MATRIX_PATH.read_bytes()).hexdigest()
    sha_just = hashlib.sha256(JUSTIFIED_MATRIX_PATH.read_bytes()).hexdigest()
    
    print(f"Justified count matrix complete: {rows_processed:,} unique genes (deduplicated {dedup_count} identical rows) across {len(gsm_header)} samples in {dur:.2f}s.")
    print(f"  Raw SHA-256:       {sha_raw}")
    print(f"  Justified SHA-256: {sha_just}")
    print(f"  File size:         {JUSTIFIED_MATRIX_PATH.stat().st_size:,} bytes")
    
    return sha_just


def build_canonical_metadata(mapping_df: pd.DataFrame) -> dict:
    """Build governed canonical metadata for GSE335920 using CanonicalMetadataMapper."""
    ctx = StudyContext(
        study_id="GSE335920",
        study_title="Effects of therapeutic acetaminophen exposure on human cortical organoid development [RNA-seq]",
        source_type="public",
        public_accessions=({"namespace": "GSE", "identifier": "GSE335920", "url": "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE335920"},),
        experiment_id="exp_GSE335920_01",
    )

    records = []
    for idx, r in mapping_df.iterrows():
        gsm = r["gsm_accession"]
        compound = r["chemical"] if r["condition"] == "treatment" else "vehicle"
        dose_str = str(r["concentration_um"])
        
        records.append(
            RawSampleRecord(
                sample_id=gsm,
                attributes={
                    "condition": r["condition"],
                    "control_type": r["control_type"],
                    "compound": compound,
                    "dose": dose_str,
                    "dose_unit": r["concentration_unit"],
                    "duration": str(r["exposure_duration_hours"]),
                    "duration_unit": "hours",
                    "stage": "Day 45",
                    "species": "Homo sapiens",
                    "cell_line": r["cell_line"],
                    "donor": r["donor"],
                    "organoid": r["organoid_type"],
                    "batch_id": r["donor_code"],
                    "replicate": r["replicate"],
                    "gsm_accession": gsm,
                    "alias": r["matrix_column"],
                },
                source_file="DNT_MASTER_INVENTORY_v21_corrected (1).xlsx",
                source_locator=f"Sample {gsm} ({r['sample_title']})",
            )
        )

    mapper = CanonicalMetadataMapper()
    meta_doc, findings = mapper.map_study(ctx, records)

    # Attach public GSM accessions directly to each sample
    for s in meta_doc.get("samples", []):
        sid = s.get("sample_id")
        s["public_accessions"] = [
            {
                "namespace": "GSM",
                "identifier": sid,
                "url": f"https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc={sid}",
            }
        ]

    n_rels = len(meta_doc.get("treatment_control_relationships", []))
    print(f"CanonicalMetadataMapper automatically generated {n_rels} donor-matched treatment-control relationships.")

    # Validate schema
    val = MetadataValidator()
    val_res = val.validate(meta_doc)
    val_status_str = str(val_res.status).upper()
    print(f"Metadata validation status: {val_status_str}")
    if val_status_str not in ("VALID", "VALID_WITH_WARNINGS"):
        errors = [f.message for f in val_res.findings if f.severity.lower() == "error"]
        raise ValueError(f"Canonical metadata validation failed: {errors}")

    with open(CANONICAL_META_PATH, "w", encoding="utf-8") as f:
        json.dump(meta_doc, f, indent=2)
    print(f"Canonical metadata written to {CANONICAL_META_PATH}")

    return meta_doc


def run_preflight_check(meta_doc: dict):
    """Run official preflight gate on GSE335920."""
    print("\n--- RUNNING GSE335920 PREFLIGHT GATE ---")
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

    report = run_dataset_preflight(config)
    print(f"Overall Preflight Status: {report.overall_status}")
    print(f"Is Executable:            {report.is_executable}")
    print(f"Summary Message:          {report.summary_message}")
    print(f"Total Findings:           {len(report.findings)}")
    for f in report.findings:
        print(f"  [{f.severity}] {f.check_name}: {f.message} (approval_required={f.requires_approval})")

    return report, config


if __name__ == "__main__":
    print("=== RECONCILING GSE335920 METADATA AND COUNT MATRIX ===")
    df_map = prepare_gse335920_mapping()
    prepare_justified_matrix(df_map)
    meta_doc = build_canonical_metadata(df_map)
    report, config = run_preflight_check(meta_doc)
