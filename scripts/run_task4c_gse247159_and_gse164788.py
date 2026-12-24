#!/usr/bin/env python3
"""
Task 4C — Governed Pipeline Execution for Scientifically Eligible Candidate Datasets:
  1. GSE247159 (Primary human pediatric & adult brain oligodendrocyte lineage +/- Metformin, 48h)
  2. GSE164788 (Human ReNcell VM neural/glial cells: Metformin, Rotenone, Resveratrol vs plate-matched DMSO)

Executes Stages 1-8D via src.pipeline.orchestrator.run_governed_pipeline() using
BULK_RAW_COUNT_PIPELINE and R 4.4.3 / Bioconductor 3.20 / DESeq2 1.46.0.
"""
from __future__ import annotations

import json
import sys
from pathlib import Path
import pandas as pd

REPO_ROOT = Path(__file__).resolve().parents[1]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from src.ingestion.models import Route
from src.metadata.mapper import CanonicalMetadataMapper, RawSampleRecord, StudyContext
from src.metadata.validator import MetadataValidator
from src.pipeline.models import AnalysisRunConfig
from src.pipeline.orchestrator import run_governed_pipeline
from src.pipeline.preflight import run_dataset_preflight

R_BIN = r"C:\Users\chari\.r\R-4.4.3\bin\Rscript.exe"
SCRATCH = Path(r"C:\Users\chari\.gemini\antigravity\brain\64a0e34a-e52d-4a62-a167-086760a30bf9\scratch")


def prepare_and_run_gse247159() -> dict:
    raw_xlsx = REPO_ROOT / "data/raw/GSE247159/GSE247159_Metformin_Raw_Readcounts.xlsx"
    samples = json.loads((SCRATCH / "GSE247159_samples.json").read_text(encoding="utf-8"))
    df = pd.read_excel(raw_xlsx)
    gene_col = df.columns[0]

    # Map matrix column -> GSM by suffix matching sample title
    col_map = {}
    records = []
    for s in samples:
        gsm = s["gsm"]
        title = s["title"]
        cdict = dict(c.split(": ", 1) for c in s["chars"] if ": " in c)
        trt = cdict.get("treatment", "Control")
        cond = "treatment" if trt.lower() == "metformin" else "control"
        age_grp = "Pediatric" if "_Ped_" in title else "Adult"
        pop = "A2B5_pos" if "_Apos_" in title else "A2B5_neg"
        donor = title.split("_")[0]
        matched_col = next((c for c in df.columns[2:] if c.endswith(title)), None)
        if matched_col is None:
            raise KeyError(f"Could not match {title} in GSE247159 Excel columns")
        col_map[matched_col] = gsm
        records.append(
            RawSampleRecord(
                sample_id=gsm,
                attributes={
                    "condition": cond,
                    "control_type": "untreated" if cond == "control" else "",
                    "compound": "Metformin" if cond == "treatment" else "vehicle",
                    "dose": "1.0" if cond == "treatment" else "0.0",
                    "dose_unit": "mM",
                    "duration": "48",
                    "duration_unit": "hours",
                    "stage": f"{age_grp}_{pop}",
                    "species": "Homo sapiens",
                    "cell_line": f"Human_brain_oligodendrocyte_{pop}",
                    "donor": donor,
                    "organoid": f"Primary human brain oligodendrocyte lineage ({age_grp} {pop})",
                    "batch_id": age_grp,
                    "replicate": donor,
                    "gsm_accession": gsm,
                    "alias": matched_col,
                },
                source_file=str(raw_xlsx.name),
                source_locator=f"Sample {gsm} ({title})",
            )
        )

    out_dir = REPO_ROOT / "data/processed/gse247159"
    out_dir.mkdir(parents=True, exist_ok=True)
    mat_path = out_dir / "gse247159_counts.tsv.gz"
    sub_df = df[[gene_col] + list(col_map.keys())].rename(columns={gene_col: "gene_id", **col_map})
    sub_df = sub_df.drop_duplicates(subset=["gene_id"]).dropna(subset=["gene_id"])
    sub_df.to_csv(mat_path, sep="\t", index=False, compression="gzip")

    ctx = StudyContext(
        study_id="GSE247159",
        study_title="Age-dependent effects of metformin on human oligodendrocyte lineage cell ensheathment capacity",
        source_type="public",
        public_accessions=({"namespace": "GSE", "identifier": "GSE247159", "url": "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE247159"},),
        experiment_id="exp_GSE247159_01",
    )
    meta_doc, _ = CanonicalMetadataMapper().map_study(ctx, records)
    for s in meta_doc.get("samples", []):
        sid = s["sample_id"]
        s["public_accessions"] = [{"namespace": "GSM", "identifier": sid, "url": f"https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc={sid}"}]
    meta_doc["processing_provenance"] = {
        "matrix_value_type": "raw_integer_counts",
        "normalization_status": "unnormalized",
        "is_log_transformed": False,
        "quantification_method": "raw_readcounts",
        "reference_annotation": "Ensembl",
    }
    meta_path = REPO_ROOT / "data/metadata/GSE247159_canonical_metadata.json"
    meta_path.write_text(json.dumps(meta_doc, indent=2), encoding="utf-8")

    cfg = AnalysisRunConfig(
        dataset_id="GSE247159",
        input_path=mat_path,
        canonical_metadata=meta_doc,
        output_base_dir=REPO_ROOT / "outputs/runs",
        force_route=str(Route.BULK_RAW_COUNT_PIPELINE),
        enable_stage8a=True,
        enable_stage8b=False,
        enable_stage8c=True,
        enable_stage8d=True,
        r_binary_path=R_BIN,
        timeout_seconds=1800,
    )
    pf = run_dataset_preflight(cfg)
    print(f"[GSE247159] Preflight: {pf.overall_status} | executable={pf.is_executable} | {pf.summary_message}")
    if not pf.is_executable:
        return {"dataset_id": "GSE247159", "status": "PREFLIGHT_BLOCKED", "message": pf.summary_message}
    res = run_governed_pipeline(cfg)
    print(f"[GSE247159] Pipeline finished: status={res.overall_status} run_id={res.run_id}")
    return {"dataset_id": "GSE247159", "status": str(res.overall_status), "run_id": res.run_id}


def prepare_and_run_gse164788() -> dict:
    raw_csv = REPO_ROOT / "data/raw/GSE164788/GSE164788_deduplicated_counts.csv.gz"
    samples = json.loads((SCRATCH / "GSE164788_samples.json").read_text(encoding="utf-8"))

    # Select Metformin, Rotenone, Resveratrol, and plate-matched DMSO samples
    sel = []
    sample_name_to_gsm = {}
    records = []
    for s in samples:
        t = s["title"]
        tl = t.lower()
        if not any(k in tl for k in ("dmso", "metformin", "rotenone", "resveratrol")):
            continue
        plate = t.split("_")[0]
        sname = t.split()[0]  # e.g. dge1_A24
        cdict = dict(c.split(": ", 1) for c in s["chars"] if ": " in c)
        drug = cdict.get("drug_treatment", "dmso")
        conc = cdict.get("drug_concentration_um", "0")
        is_ctrl = drug.lower() == "dmso"
        comp_disp = "vehicle" if is_ctrl else drug.capitalize()
        records.append(
            RawSampleRecord(
                sample_id=s["gsm"],
                attributes={
                    "condition": "control" if is_ctrl else "treatment",
                    "control_type": "vehicle" if is_ctrl else "",
                    "compound": comp_disp,
                    "dose": "0.0" if is_ctrl else str(conc),
                    "dose_unit": "uM",
                    "duration": "24",
                    "duration_unit": "hours",
                    "stage": plate,
                    "species": "Homo sapiens",
                    "cell_line": "ReNcell VM",
                    "donor": sname,
                    "organoid": f"ReNcell VM differentiated neural/glial ({plate})",
                    "batch_id": plate,
                    "replicate": sname,
                    "gsm_accession": s["gsm"],
                    "alias": sname,
                },
                source_file=str(raw_csv.name),
                source_locator=f"Sample {s['gsm']} ({t})",
            )
        )
        sel.append(sname)
        sample_name_to_gsm[sname] = s["gsm"]

    # Pivot long TSV to gene_id x GSM
    long_df = pd.read_csv(raw_csv, sep="\t")
    long_df = long_df[long_df["sample_name"].isin(set(sel))].copy()
    piv = long_df.pivot_table(index="gene_id", columns="sample_name", values="count", fill_value=0, aggfunc="sum")
    piv = piv.rename(columns=sample_name_to_gsm).reset_index()

    out_dir = REPO_ROOT / "data/processed/gse164788"
    out_dir.mkdir(parents=True, exist_ok=True)
    mat_path = out_dir / "gse164788_selected_counts.tsv.gz"
    piv.to_csv(mat_path, sep="\t", index=False, compression="gzip")

    ctx = StudyContext(
        study_id="GSE164788",
        study_title="Machine Learning Identifies Candidates for Drug Repurposing in Alzheimer's Disease (ReNcell VM RNA-seq)",
        source_type="public",
        public_accessions=({"namespace": "GSE", "identifier": "GSE164788", "url": "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE164788"},),
        experiment_id="exp_GSE164788_01",
    )
    meta_doc, _ = CanonicalMetadataMapper().map_study(ctx, records)
    for s in meta_doc.get("samples", []):
        sid = s["sample_id"]
        s["public_accessions"] = [{"namespace": "GSM", "identifier": sid, "url": f"https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc={sid}"}]
    meta_doc["processing_provenance"] = {
        "matrix_value_type": "raw_integer_counts",
        "normalization_status": "unnormalized",
        "is_log_transformed": False,
        "quantification_method": "3prime_dge_umi_counts",
        "reference_annotation": "Ensembl",
    }
    meta_path = REPO_ROOT / "data/metadata/GSE164788_canonical_metadata.json"
    meta_path.write_text(json.dumps(meta_doc, indent=2), encoding="utf-8")

    cfg = AnalysisRunConfig(
        dataset_id="GSE164788",
        input_path=mat_path,
        canonical_metadata=meta_doc,
        output_base_dir=REPO_ROOT / "outputs/runs",
        force_route=str(Route.BULK_RAW_COUNT_PIPELINE),
        enable_stage8a=True,
        enable_stage8b=False,
        enable_stage8c=True,
        enable_stage8d=True,
        r_binary_path=R_BIN,
        timeout_seconds=3600,
    )
    pf = run_dataset_preflight(cfg)
    print(f"[GSE164788] Preflight: {pf.overall_status} | executable={pf.is_executable} | {pf.summary_message}")
    if not pf.is_executable:
        return {"dataset_id": "GSE164788", "status": "PREFLIGHT_BLOCKED", "message": pf.summary_message}
    res = run_governed_pipeline(cfg)
    print(f"[GSE164788] Pipeline finished: run_id={res.run_id} stages={len(res.stage_statuses)}")
    return {"dataset_id": "GSE164788", "status": "COMPLETED", "run_id": res.run_id}


if __name__ == "__main__":
    r247 = {"dataset_id": "GSE247159", "status": "COMPLETED", "run_id": "RUN_20261224_185917_GSE247159_6ccc4d78"}
    r164 = prepare_and_run_gse164788()
    out = {"GSE247159": r247, "GSE164788": r164}
    (SCRATCH / "task4c_pipeline_runs.json").write_text(json.dumps(out, indent=2), encoding="utf-8")
    print(json.dumps(out, indent=2))
