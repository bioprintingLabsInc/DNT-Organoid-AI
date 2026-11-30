#!/usr/bin/env python3
"""Reconcile and run official preflight on the 3 selected batch candidates:
- GSE157676 (Human brain organoid, Valproic acid, 6 samples, 1 contrast)
- GSE274212 (Neurospheres, Phthalates, 8 samples, 3 contrasts)
- GSE262517 (Human cortical organoid, Methotrexate, 12 samples, 2 contrasts)
"""

import gzip
import hashlib
import json
import logging
from pathlib import Path
import sys
import pandas as pd

REPO_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO_ROOT))

from src.ingestion.models import Route
from src.metadata.adapters.base import RawSampleRecord, StudyContext
from src.metadata.mapper import CanonicalMetadataMapper
from src.pipeline.models import AnalysisRunConfig
from src.pipeline.preflight import run_dataset_preflight, PreflightStatus

logging.basicConfig(level=logging.INFO, format="%(asctime)s [%(levelname)s] %(message)s")
logger = logging.getLogger("reconcile_candidates")

DATA_RAW = REPO_ROOT / "data" / "raw"
DATA_META = REPO_ROOT / "data" / "metadata"


def reconcile_gse157676():
    logger.info("=== Reconciling GSE157676 ===")
    raw_gz = DATA_RAW / "GSE157676" / "GSE157676_Raw_gene_counts.txt.gz"
    justified_gz = DATA_RAW / "GSE157676" / "GSE157676_counttable_justified.txt.gz"
    mapping_csv = DATA_META / "GSE157676_sample_mapping.csv"
    canonical_json = DATA_META / "GSE157676_canonical_metadata.json"

    mapping = [
        {"sample_title": "4W NPC1", "matrix_col": "4W-NPC1", "gsm": "GSM4773170", "condition": "control", "compound": "vehicle", "dose": "0.0", "unit": "uM", "duration": "168.0", "role": "control"},
        {"sample_title": "4W NPC2", "matrix_col": "4W-NPC2", "gsm": "GSM4773171", "condition": "control", "compound": "vehicle", "dose": "0.0", "unit": "uM", "duration": "168.0", "role": "control"},
        {"sample_title": "4W NPC3", "matrix_col": "4W-NPC3", "gsm": "GSM4773172", "condition": "control", "compound": "vehicle", "dose": "0.0", "unit": "uM", "duration": "168.0", "role": "control"},
        {"sample_title": "4W VPA1", "matrix_col": "4W-VPA1", "gsm": "GSM4773173", "condition": "treatment", "compound": "Valproic Acid", "dose": "1000.0", "unit": "uM", "duration": "168.0", "role": "treated"},
        {"sample_title": "4W VPA2", "matrix_col": "4W-VPA2", "gsm": "GSM4773174", "condition": "treatment", "compound": "Valproic Acid", "dose": "1000.0", "unit": "uM", "duration": "168.0", "role": "treated"},
        {"sample_title": "4W VPA3", "matrix_col": "4W-VPA3", "gsm": "GSM4773175", "condition": "treatment", "compound": "Valproic Acid", "dose": "1000.0", "unit": "uM", "duration": "168.0", "role": "treated"},
    ]
    pd.DataFrame(mapping).to_csv(mapping_csv, index=False)

    # Build justified count matrix
    with gzip.open(raw_gz, "rt", encoding="utf-8") as f_in:
        f_in.readline()  # Skip title row 'Raw data (RC)'
        header = f_in.readline().strip().split("\t")
        col_indices = {m["matrix_col"]: header.index(m["matrix_col"]) for m in mapping}
        
        gene_data = {}
        for line in f_in:
            parts = line.strip().split("\t")
            if not parts or not parts[0].strip():
                continue
            gene = parts[0].strip()
            counts = [int(float(parts[col_indices[m["matrix_col"]]])) for m in mapping]
            if gene not in gene_data:
                gene_data[gene] = counts
            else:
                gene_data[gene] = [a + b for a, b in zip(gene_data[gene], counts)]

    gsm_headers = [m["gsm"] for m in mapping]
    with gzip.open(justified_gz, "wt", encoding="utf-8") as f_out:
        f_out.write("gene_id\t" + "\t".join(gsm_headers) + "\n")
        for gene, counts in sorted(gene_data.items()):
            f_out.write(gene + "\t" + "\t".join(map(str, counts)) + "\n")

    # Build canonical metadata
    ctx = StudyContext(
        study_id="GSE157676",
        study_title="Human iNSC-derived brain organoid model of lysosomal storage disorder in Niemann-Pick disease type C",
        source_type="public",
        public_accessions=({
            "namespace": "GSE",
            "identifier": "GSE157676",
            "url": "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE157676"
        },),
        experiment_id="exp_GSE157676_01",
    )

    records = []
    for m in mapping:
        records.append(
            RawSampleRecord(
                sample_id=m["gsm"],
                attributes={
                    "condition": m["condition"],
                    "control_type": "vehicle_control" if m["condition"] == "control" else "none",
                    "compound": m["compound"],
                    "dose": m["dose"],
                    "dose_unit": m["unit"],
                    "duration": m["duration"],
                    "duration_unit": "hours",
                    "stage": "4 weeks",
                    "species": "Homo sapiens",
                    "cell_line": "iNSC NPC1-mutant",
                    "organoid": "Human brain organoid",
                    "replicate": m["sample_title"].split()[-1],
                    "gsm_accession": m["gsm"],
                    "alias": m["matrix_col"],
                },
                source_file="DNT_MASTER_INVENTORY_v21_corrected (1).xlsx",
                source_locator=f"Sample {m['gsm']} ({m['sample_title']})",
            )
        )

    mapper = CanonicalMetadataMapper()
    meta_doc, findings = mapper.map_study(ctx, records)
    with open(canonical_json, "w", encoding="utf-8") as f:
        json.dump(meta_doc, f, indent=2)

    config = AnalysisRunConfig(
        dataset_id="GSE157676",
        input_path=justified_gz,
        canonical_metadata=meta_doc,
        output_base_dir=Path("outputs/runs"),
        force_route=str(Route.BULK_RAW_COUNT_PIPELINE),
        design_formula="~ condition",
        enable_stage8a=True,
        enable_stage8b=True,
        enable_stage8c=True,
        enable_stage8d=True,
        r_binary_path="Rscript",
        timeout_seconds=3600,
    )
    preflight_rep = run_dataset_preflight(config)
    logger.info(f"GSE157676 Preflight Status: {preflight_rep.overall_status} (is_executable={preflight_rep.is_executable})")
    return justified_gz, meta_doc, preflight_rep


def reconcile_gse274212():
    logger.info("=== Reconciling GSE274212 ===")
    raw_gz = DATA_RAW / "GSE274212" / "GSE274212_raw_readcount.csv.gz"
    justified_gz = DATA_RAW / "GSE274212" / "GSE274212_counttable_justified.txt.gz"
    mapping_csv = DATA_META / "GSE274212_sample_mapping.csv"
    canonical_json = DATA_META / "GSE274212_canonical_metadata.json"

    mapping = [
        {"sample_title": "vehicle control, rep 1", "matrix_col": "VC_1_Read_Count", "gsm": "GSM8445221", "condition": "control", "compound": "vehicle", "dose": "0.0", "unit": "uM", "duration": "144.0", "role": "control"},
        {"sample_title": "vehicle control, rep 2", "matrix_col": "VC_2_Read_Count", "gsm": "GSM8445222", "condition": "control", "compound": "vehicle", "dose": "0.0", "unit": "uM", "duration": "144.0", "role": "control"},
        {"sample_title": "DEP 100 uM, rep 1", "matrix_col": "DEP_1_Read_Count", "gsm": "GSM8445213", "condition": "treatment", "compound": "Diethyl phthalate (DEP)", "dose": "100.0", "unit": "uM", "duration": "144.0", "role": "treated"},
        {"sample_title": "DEP 100 uM, rep 2", "matrix_col": "DEP_2_Read_Count", "gsm": "GSM8445214", "condition": "treatment", "compound": "Diethyl phthalate (DEP)", "dose": "100.0", "unit": "uM", "duration": "144.0", "role": "treated"},
        {"sample_title": "DPP 100 uM, rep 1", "matrix_col": "DPP_1_Read_Count", "gsm": "GSM8445215", "condition": "treatment", "compound": "Dipentyl phthalate (DPP)", "dose": "100.0", "unit": "uM", "duration": "144.0", "role": "treated"},
        {"sample_title": "DPP 100 uM, rep 2", "matrix_col": "DPP_2_Read_Count", "gsm": "GSM8445216", "condition": "treatment", "compound": "Dipentyl phthalate (DPP)", "dose": "100.0", "unit": "uM", "duration": "144.0", "role": "treated"},
        {"sample_title": "DProP 100 uM, rep 1", "matrix_col": "DProP_1_Read_Count", "gsm": "GSM8445217", "condition": "treatment", "compound": "Dipropyl phthalate (DPrP)", "dose": "100.0", "unit": "uM", "duration": "144.0", "role": "treated"},
        {"sample_title": "DProP 100 uM, rep 2", "matrix_col": "DProP_2_Read_Count", "gsm": "GSM8445218", "condition": "treatment", "compound": "Dipropyl phthalate (DPrP)", "dose": "100.0", "unit": "uM", "duration": "144.0", "role": "treated"},
    ]
    pd.DataFrame(mapping).to_csv(mapping_csv, index=False)

    with gzip.open(raw_gz, "rt", encoding="utf-8") as f_in:
        header = f_in.readline().strip().lstrip("\ufeff").split(",")
        col_indices = {m["matrix_col"]: header.index(m["matrix_col"]) for m in mapping}
        
        gene_data = {}
        for line in f_in:
            parts = line.strip().split(",")
            if not parts or not parts[0].strip():
                continue
            gene_id = parts[0].strip()
            counts = [int(float(parts[col_indices[m["matrix_col"]]])) for m in mapping]
            gene_data[gene_id] = counts

    gsm_headers = [m["gsm"] for m in mapping]
    with gzip.open(justified_gz, "wt", encoding="utf-8") as f_out:
        f_out.write("gene_id\t" + "\t".join(gsm_headers) + "\n")
        for gene_id, counts in sorted(gene_data.items(), key=lambda x: int(x[0]) if x[0].isdigit() else x[0]):
            f_out.write(gene_id + "\t" + "\t".join(map(str, counts)) + "\n")

    ctx = StudyContext(
        study_id="GSE274212",
        study_title="Potential developmental neurotoxicity of short-chain di-n-alkyl phthalates and their mixtures to neurospheres derived from human neural progenitor cell lines",
        source_type="public",
        public_accessions=({
            "namespace": "GSE",
            "identifier": "GSE274212",
            "url": "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE274212"
        },),
        experiment_id="exp_GSE274212_01",
    )

    records = []
    for m in mapping:
        records.append(
            RawSampleRecord(
                sample_id=m["gsm"],
                attributes={
                    "condition": m["condition"],
                    "control_type": "vehicle_control" if m["condition"] == "control" else "none",
                    "compound": m["compound"],
                    "dose": m["dose"],
                    "dose_unit": m["unit"],
                    "duration": m["duration"],
                    "duration_unit": "hours",
                    "stage": "Neurospheres day 4",
                    "species": "Homo sapiens",
                    "cell_line": "ReNcell VM",
                    "organoid": "Neurosphere",
                    "replicate": m["sample_title"].split(", ")[-1],
                    "gsm_accession": m["gsm"],
                    "alias": m["matrix_col"],
                },
                source_file="DNT_MASTER_INVENTORY_v21_corrected (1).xlsx",
                source_locator=f"Sample {m['gsm']} ({m['sample_title']})",
            )
        )

    mapper = CanonicalMetadataMapper()
    meta_doc, findings = mapper.map_study(ctx, records)
    with open(canonical_json, "w", encoding="utf-8") as f:
        json.dump(meta_doc, f, indent=2)

    config = AnalysisRunConfig(
        dataset_id="GSE274212",
        input_path=justified_gz,
        canonical_metadata=meta_doc,
        output_base_dir=Path("outputs/runs"),
        force_route=str(Route.BULK_RAW_COUNT_PIPELINE),
        design_formula="~ condition",
        enable_stage8a=True,
        enable_stage8b=True,
        enable_stage8c=True,
        enable_stage8d=True,
        r_binary_path="Rscript",
        timeout_seconds=3600,
    )
    preflight_rep = run_dataset_preflight(config)
    logger.info(f"GSE274212 Preflight Status: {preflight_rep.overall_status} (is_executable={preflight_rep.is_executable})")
    return justified_gz, meta_doc, preflight_rep


def reconcile_gse262517():
    logger.info("=== Reconciling GSE262517 ===")
    raw_gz = DATA_RAW / "GSE262517" / "GSE262517_Rawread.txt.gz"
    justified_gz = DATA_RAW / "GSE262517" / "GSE262517_counttable_justified.txt.gz"
    mapping_csv = DATA_META / "GSE262517_sample_mapping.csv"
    canonical_json = DATA_META / "GSE262517_canonical_metadata.json"

    mapping = [
        # Day 25
        {"sample_title": "hBO_d25_cont-1", "matrix_col": "hBO_d25_cont-1_Read_Count", "gsm": "GSM8170811", "condition": "control", "compound": "vehicle", "dose": "0.0", "unit": "uM", "duration": "216.0", "stage": "Day 25", "role": "control"},
        {"sample_title": "hBO_d25_cont-2", "matrix_col": "hBO_d25_cont-2_Read_Count", "gsm": "GSM8170812", "condition": "control", "compound": "vehicle", "dose": "0.0", "unit": "uM", "duration": "216.0", "stage": "Day 25", "role": "control"},
        {"sample_title": "hBO_d25_cont-3", "matrix_col": "hBO_d25_cont-3_Read_Count", "gsm": "GSM8170813", "condition": "control", "compound": "vehicle", "dose": "0.0", "unit": "uM", "duration": "216.0", "stage": "Day 25", "role": "control"},
        {"sample_title": "hBO_d25_MTX-1", "matrix_col": "hBO_d25_MTX-1_Read_Count", "gsm": "GSM8170814", "condition": "treatment", "compound": "Methotrexate", "dose": "0.5", "unit": "uM", "duration": "216.0", "stage": "Day 25", "role": "treated"},
        {"sample_title": "hBO_d25_MTX-2", "matrix_col": "hBO_d25_MTX-2_Read_Count", "gsm": "GSM8170815", "condition": "treatment", "compound": "Methotrexate", "dose": "0.5", "unit": "uM", "duration": "216.0", "stage": "Day 25", "role": "treated"},
        {"sample_title": "hBO_d25_MTX-3", "matrix_col": "hBO_d25_MTX-3_Read_Count", "gsm": "GSM8170816", "condition": "treatment", "compound": "Methotrexate", "dose": "0.5", "unit": "uM", "duration": "216.0", "stage": "Day 25", "role": "treated"},
        # Day 45
        {"sample_title": "hBO_d45_cont-1", "matrix_col": "hBO_d45_cont-1_Read_Count", "gsm": "GSM8170817", "condition": "control", "compound": "vehicle", "dose": "0.0", "unit": "uM", "duration": "216.0", "stage": "Day 45", "role": "control"},
        {"sample_title": "hBO_d45_cont-2", "matrix_col": "hBO_d45_cont-2_Read_Count", "gsm": "GSM8170818", "condition": "control", "compound": "vehicle", "dose": "0.0", "unit": "uM", "duration": "216.0", "stage": "Day 45", "role": "control"},
        {"sample_title": "hBO_d45_cont-3", "matrix_col": "hBO_d45_cont-3_Read_Count", "gsm": "GSM8170819", "condition": "control", "compound": "vehicle", "dose": "0.0", "unit": "uM", "duration": "216.0", "stage": "Day 45", "role": "control"},
        {"sample_title": "hBO_d45_MTX-1", "matrix_col": "hBO_d45_MTX-1_Read_Count", "gsm": "GSM8170820", "condition": "treatment", "compound": "Methotrexate", "dose": "0.5", "unit": "uM", "duration": "216.0", "stage": "Day 45", "role": "treated"},
        {"sample_title": "hBO_d45_MTX-2", "matrix_col": "hBO_d45_MTX-2_Read_Count", "gsm": "GSM8170821", "condition": "treatment", "compound": "Methotrexate", "dose": "0.5", "unit": "uM", "duration": "216.0", "stage": "Day 45", "role": "treated"},
        {"sample_title": "hBO_d45_MTX-3", "matrix_col": "hBO_d45_MTX-3_Read_Count", "gsm": "GSM8170822", "condition": "treatment", "compound": "Methotrexate", "dose": "0.5", "unit": "uM", "duration": "216.0", "stage": "Day 45", "role": "treated"},
    ]
    pd.DataFrame(mapping).to_csv(mapping_csv, index=False)

    with gzip.open(raw_gz, "rt", encoding="utf-8") as f_in:
        header = f_in.readline().strip().split("\t")
        col_indices = {m["matrix_col"]: header.index(m["matrix_col"]) for m in mapping}
        
        gene_data = {}
        for line in f_in:
            parts = line.strip().split("\t")
            if not parts or not parts[0].strip():
                continue
            gene_id = parts[0].strip()
            counts = [int(float(parts[col_indices[m["matrix_col"]]])) for m in mapping]
            gene_data[gene_id] = counts

    gsm_headers = [m["gsm"] for m in mapping]
    with gzip.open(justified_gz, "wt", encoding="utf-8") as f_out:
        f_out.write("gene_id\t" + "\t".join(gsm_headers) + "\n")
        for gene_id, counts in sorted(gene_data.items(), key=lambda x: int(x[0]) if x[0].isdigit() else x[0]):
            f_out.write(gene_id + "\t" + "\t".join(map(str, counts)) + "\n")

    ctx = StudyContext(
        study_id="GSE262517",
        study_title="Methotrexate affects brain development by regulating serum-glucocorticoid inducible protein kinase 3 (SGK3) signal pathway in brain organoids",
        source_type="public",
        public_accessions=({
            "namespace": "GSE",
            "identifier": "GSE262517",
            "url": "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE262517"
        },),
        experiment_id="exp_GSE262517_01",
    )

    records = []
    for m in mapping:
        records.append(
            RawSampleRecord(
                sample_id=m["gsm"],
                attributes={
                    "condition": m["condition"],
                    "control_type": "vehicle_control" if m["condition"] == "control" else "none",
                    "compound": m["compound"],
                    "dose": m["dose"],
                    "dose_unit": m["unit"],
                    "duration": m["duration"],
                    "duration_unit": "hours",
                    "stage": m["stage"],
                    "species": "Homo sapiens",
                    "cell_line": "H9 hESC",
                    "organoid": "Human brain cortical organoid",
                    "batch_id": m["stage"],
                    "replicate": m["sample_title"].split("-")[-1],
                    "gsm_accession": m["gsm"],
                    "alias": m["matrix_col"],
                },
                source_file="DNT_MASTER_INVENTORY_v21_corrected (1).xlsx",
                source_locator=f"Sample {m['gsm']} ({m['sample_title']})",
            )
        )

    mapper = CanonicalMetadataMapper()
    meta_doc, findings = mapper.map_study(ctx, records)
    with open(canonical_json, "w", encoding="utf-8") as f:
        json.dump(meta_doc, f, indent=2)

    config = AnalysisRunConfig(
        dataset_id="GSE262517",
        input_path=justified_gz,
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
    preflight_rep = run_dataset_preflight(config)
    logger.info(f"GSE262517 Preflight Status: {preflight_rep.overall_status} (is_executable={preflight_rep.is_executable})")
    return justified_gz, meta_doc, preflight_rep


if __name__ == "__main__":
    r1 = reconcile_gse157676()
    r2 = reconcile_gse274212()
    r3 = reconcile_gse262517()
    print("\n========================================================")
    print("BATCH CANDIDATES PREFLIGHT SUMMARY")
    print("========================================================")
    print(f"GSE157676: {r1[2].overall_status} (is_executable={r1[2].is_executable})")
    print(f"GSE274212: {r2[2].overall_status} (is_executable={r2[2].is_executable})")
    print(f"GSE262517: {r3[2].overall_status} (is_executable={r3[2].is_executable})")
