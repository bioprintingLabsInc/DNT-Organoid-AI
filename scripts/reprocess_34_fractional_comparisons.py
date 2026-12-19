"""Targeted reprocessing of the 34 approved fractional-count comparisons (GSE324518, GSE335920, GSE171566).

Executes Stages 1-8D sequentially using the universal StatisticalMethodSelector
(limma-voom for GSE324518 and GSE335920; edgeR-TMM for GSE171566) while preserving
all historical runs in outputs/runs/.
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import pandas as pd

REPO_ROOT = Path(__file__).resolve().parents[1]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from src.pipeline.models import AnalysisRunConfig, StageStatus
from src.pipeline.orchestrator import run_governed_pipeline

R_BIN = r"C:\Users\chari\.r\R-4.4.3\bin\Rscript.exe"
STAGING_DIR = REPO_ROOT / "data" / "processed" / "targeted_reprocessing"


def prepare_gse324518() -> tuple[Path, dict]:
    STAGING_DIR.mkdir(parents=True, exist_ok=True)
    out_tsv = STAGING_DIR / "GSE324518_unrounded_read_counts.tsv.gz"
    raw_df = pd.read_csv(REPO_ROOT / "data/raw/GSE324518/GSE324518_gene_expression.txt.gz", sep="\t")
    smap = pd.read_csv(REPO_ROOT / "data/metadata/GSE324518_sample_mapping.csv")
    col_to_gsm = dict(zip(smap["matrix_col"], smap["gsm"]))
    cols = ["gene_id"] + [c for c in smap["matrix_col"] if c in raw_df.columns]
    sub = raw_df[cols].rename(columns=col_to_gsm)
    sub.to_csv(out_tsv, sep="\t", index=False, compression="gzip")

    meta = json.loads((REPO_ROOT / "data/metadata/GSE324518_canonical_metadata.json").read_text(encoding="utf-8"))
    meta["processing_provenance"] = {
        "matrix_value_type": "estimated_counts",
        "normalization_status": "unnormalized",
        "is_log_transformed": False,
        "quantification_method": "featureCounts",
        "software_pipeline": "HISAT + featureCounts (unrounded read_count_*)",
        "reference_annotation": "NCBI Entrez",
    }
    return out_tsv, meta


def prepare_gse335920() -> tuple[Path, dict]:
    STAGING_DIR.mkdir(parents=True, exist_ok=True)
    out_tsv = STAGING_DIR / "GSE335920_unrounded_rsem_counts.tsv.gz"
    raw_df = pd.read_csv(REPO_ROOT / "data/raw/GSE335920/GSE335920_raw_counts_BulkRNAseq_APAP_organoids.csv.gz")
    if raw_df.columns[0].startswith("Unnamed") or raw_df.columns[0] == "":
        raw_df = raw_df.rename(columns={raw_df.columns[0]: "gene_id"})
    smap = pd.read_csv(REPO_ROOT / "data/metadata/GSE335920_sample_mapping.csv")
    col_to_gsm = dict(zip(smap["matrix_column"], smap["gsm_accession"]))
    cols = ["gene_id"] + [c for c in smap["matrix_column"] if c in raw_df.columns]
    sub = raw_df[cols].rename(columns=col_to_gsm)
    if sub["gene_id"].duplicated().any():
        sub = sub.groupby("gene_id", sort=False, as_index=False).sum(numeric_only=True)
    sub.to_csv(out_tsv, sep="\t", index=False, compression="gzip")

    meta = json.loads((REPO_ROOT / "data/metadata/GSE335920_canonical_metadata.json").read_text(encoding="utf-8"))
    meta["processing_provenance"] = {
        "matrix_value_type": "estimated_counts",
        "normalization_status": "unnormalized",
        "is_log_transformed": False,
        "quantification_method": "RSEM",
        "software_pipeline": "RSEM (unrounded expected counts)",
        "reference_annotation": "Ensembl",
    }
    return out_tsv, meta


def prepare_gse171566() -> tuple[Path, dict]:
    STAGING_DIR.mkdir(parents=True, exist_ok=True)
    out_tsv = STAGING_DIR / "GSE171566_unrounded_salmon_counts.tsv.gz"
    txt = (REPO_ROOT / "data/raw/GSE171566/GSE171566_geo_brief.txt").read_text(encoding="utf-8")
    title_to_gsm: dict[str, str] = {}
    for block in txt.split("^SAMPLE = ")[1:]:
        lines = block.splitlines()
        gsm = lines[0].strip()
        for line in lines:
            if line.startswith("!Sample_title = "):
                title_to_gsm[line.split(" = ", 1)[1].strip()] = gsm

    meta = json.loads((REPO_ROOT / "data/metadata/GSE171566_canonical_metadata.json").read_text(encoding="utf-8"))
    meta_gsms = {s["sample_id"] for s in meta.get("samples", [])}

    raw_df = pd.read_csv(REPO_ROOT / "data/raw/GSE171566/GSE171566_counts.csv.gz")
    if raw_df.columns[0].startswith("Unnamed") or raw_df.columns[0] == "":
        raw_df = raw_df.rename(columns={raw_df.columns[0]: "gene_id"})

    keep_cols = ["gene_id"]
    rename_map: dict[str, str] = {}
    for col in raw_df.columns[1:]:
        gsm = title_to_gsm.get(col)
        if gsm and gsm in meta_gsms:
            keep_cols.append(col)
            rename_map[col] = gsm
    sub = raw_df[keep_cols].rename(columns=rename_map)
    sub.to_csv(out_tsv, sep="\t", index=False, compression="gzip")

    meta["processing_provenance"] = {
        "matrix_value_type": "estimated_counts",
        "normalization_status": "unnormalized",
        "is_log_transformed": False,
        "quantification_method": "Salmon",
        "software_pipeline": "Salmon (gene-level NumReads without EffectiveLength)",
        "reference_annotation": "HGNC Symbol",
    }
    return out_tsv, meta


def run_dataset(dataset_id: str) -> dict:
    preparers = {
        "GSE324518": prepare_gse324518,
        "GSE335920": prepare_gse335920,
        "GSE171566": prepare_gse171566,
    }
    input_path, meta = preparers[dataset_id]()
    col_disp = (
        {
            "decision": "EXCLUDE_COLLISIONS",
            "rationale": "Exclude canonical gene symbol collisions without collapsing, matching prior validated GSE171566 run.",
            "reviewer": "Pipeline_Governance",
            "review_date": "2026-12-18",
        }
        if dataset_id == "GSE171566"
        else None
    )
    res = run_governed_pipeline(
        AnalysisRunConfig(
            dataset_id=dataset_id,
            input_path=input_path,
            canonical_metadata=meta,
            output_base_dir=REPO_ROOT / "outputs" / "runs",
            force_route="BULK_RAW_COUNT_PIPELINE",
            collision_disposition=col_disp,
            enable_stage8a=True,
            enable_stage8b=False,
            enable_stage8c=True,
            enable_stage8d=True,
            r_binary_path=R_BIN,
            timeout_seconds=1200,
        )
    )
    run_dir = REPO_ROOT / "outputs" / "runs" / res.run_id
    manifest = json.loads((run_dir / "run_manifest.json").read_text(encoding="utf-8"))
    summary = {
        "dataset_id": dataset_id,
        "run_id": res.run_id,
        "run_dir": str(run_dir),
        "overall_status": manifest.get("overall_status"),
        "stages": {
            k: (v.status.value if hasattr(v.status, "value") else str(v.status))
            for k, v in res.stage_records.items()
        },
        "error_message": manifest.get("error_message"),
    }
    print(json.dumps(summary, indent=2))
    return summary


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--dataset", required=True, choices=["GSE324518", "GSE335920", "GSE171566"])
    args = parser.parse_args()
    run_dataset(args.dataset)
