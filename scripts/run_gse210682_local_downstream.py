"""Retrieve verified 14-sample GSE210682 count matrix from Google Drive and run Stages 1-8D locally.

Executes BULK_RAW_COUNT_PIPELINE (DESeq2 + Stages 8A, 8C, 8D) on the local Windows
workstation using the validated R 4.4.3 / Bioconductor 3.20 environment.
"""
from __future__ import annotations

import hashlib
import json
import shutil
import subprocess
import sys
from pathlib import Path

import numpy as np
import pandas as pd

REPO_ROOT = Path(__file__).resolve().parents[1]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from src.pipeline.models import AnalysisRunConfig
from src.pipeline.orchestrator import run_governed_pipeline

R_BIN = r"C:\Users\chari\.r\R-4.4.3\bin\Rscript.exe"
DRIVE_COUNTS_FOLDER_ID = "1vWSHd9HnQRMKSEd_J0XL7XYWBaKIqW2B"
DRIVE_RSEQC_FOLDER_ID = "1mQkCDSzxqD_JNvFsRg1iVkPAjtk2z4SQ"
LOCAL_STAGE_DIR = REPO_ROOT / "data" / "processed" / "gse210682_colab_counts"


def _download_from_drive(folder_id: str, filename: str, dest: Path) -> Path:
    gdrive_exe = shutil.which("gdrive") or "gdrive"
    ls_proc = subprocess.run(
        [gdrive_exe, "readonly", "ls", folder_id, "--max", "0", "--json"],
        capture_output=True,
        text=True,
        check=True,
    )
    items = json.loads(ls_proc.stdout)
    matches = [i for i in items if i["name"] == filename]
    if not matches:
        raise FileNotFoundError(f"'{filename}' not found in Google Drive folder {folder_id}.")
    file_id = matches[0]["id"]
    dest.parent.mkdir(parents=True, exist_ok=True)
    subprocess.run([gdrive_exe, "readonly", "download", file_id], cwd=str(dest.parent), check=True)
    dl_tmp = dest.parent / "download"
    if dl_tmp.exists():
        dl_tmp.replace(dest)
    return dest


def main() -> None:
    LOCAL_STAGE_DIR.mkdir(parents=True, exist_ok=True)
    counts_tsv = _download_from_drive(DRIVE_COUNTS_FOLDER_ID, "GSE210682_counts.tsv", LOCAL_STAGE_DIR / "GSE210682_counts.tsv")
    prov_json = _download_from_drive(DRIVE_COUNTS_FOLDER_ID, "GSE210682_counts_provenance.json", LOCAL_STAGE_DIR / "GSE210682_counts_provenance.json")
    _download_from_drive(DRIVE_RSEQC_FOLDER_ID, "GSE210682_strandedness_evidence.json", LOCAL_STAGE_DIR / "GSE210682_strandedness_evidence.json")

    prov = json.loads(prov_json.read_text(encoding="utf-8"))
    observed_sha = hashlib.sha256(counts_tsv.read_bytes()).hexdigest()
    assert observed_sha == prov["counts_tsv_sha256"], f"SHA-256 mismatch: {observed_sha} != {prov['counts_tsv_sha256']}"

    manifest = json.loads((REPO_ROOT / "data/manifests/gse210682_sra_manifest.json").read_text(encoding="utf-8"))
    expected_samples = [s["gsm_accession"] for s in manifest["samples"]]
    df = pd.read_csv(counts_tsv, sep="\t")
    missing = [s for s in expected_samples if s not in df.columns]
    assert not missing, f"Count matrix missing expected samples: {missing}"
    num_vals = df[expected_samples].to_numpy(dtype=float)
    assert np.all(np.isfinite(num_vals)) and np.all(num_vals >= 0) and np.all(num_vals == np.floor(num_vals)), (
        "GSE210682_counts.tsv must contain non-negative integer counts."
    )

    canonical_meta = json.loads((REPO_ROOT / "data/metadata/GSE210682_canonical_metadata.json").read_text(encoding="utf-8"))
    canonical_meta["processing_provenance"] = {
        "matrix_value_type": "raw_integer_counts",
        "normalization_status": "unnormalized",
        "is_log_transformed": False,
        "quantification_method": "featureCounts",
        "software_pipeline": f"STAR + featureCounts (-s {prov.get('strandedness_flag')})",
        "reference_annotation": "Ensembl 112",
    }

    res = run_governed_pipeline(
        AnalysisRunConfig(
            dataset_id="GSE210682",
            input_path=counts_tsv,
            canonical_metadata=canonical_meta,
            output_base_dir=REPO_ROOT / "outputs" / "runs",
            force_route="BULK_RAW_COUNT_PIPELINE",
            enable_stage8a=True,
            enable_stage8b=False,
            enable_stage8c=True,
            enable_stage8d=True,
            r_binary_path=R_BIN,
            timeout_seconds=1200,
        )
    )
    run_dir = REPO_ROOT / "outputs" / "runs" / res.run_id
    man = json.loads((run_dir / "run_manifest.json").read_text(encoding="utf-8"))
    print(json.dumps({
        "dataset_id": "GSE210682",
        "run_id": res.run_id,
        "overall_status": man.get("overall_status"),
        "software_versions": man.get("software_versions"),
        "stages": {k: str(v.status) for k, v in res.stage_records.items()},
    }, indent=2))


if __name__ == "__main__":
    main()
