"""Independent cloud-only integrity & direct-retrieval verification via gdrive CLI.

Bypasses both local repository files and the G:\\My Drive DriveFS cache by
downloading files directly from Google Drive cloud storage by file ID.
"""

from __future__ import annotations

import json
from pathlib import Path
import subprocess
import sys
import tempfile
import time
from typing import Any

import pandas as pd

REPO_ROOT = Path(__file__).resolve().parents[2]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from src.pipeline.remote_storage import compute_gunzip_sha256, compute_sha256


def _download_from_cloud(file_id: str, dest_path: Path, max_retries: int = 5) -> None:
    delay = 15.0
    for attempt in range(max_retries):
        proc = subprocess.run(
            f'gdrive readonly download {file_id} -o "{dest_path}"',
            shell=True,
            capture_output=True,
            text=True,
            check=False,
        )
        if proc.returncode == 0 and dest_path.exists():
            return
        err = (proc.stderr or proc.stdout or "").lower()
        if "ratelimitexceeded" in err or "quota exceeded" in err or "403" in err:
            time.sleep(min(delay, 60.0))
            delay = min(delay * 1.5, 60.0)
            continue
        raise RuntimeError(f"gdrive readonly download {file_id} failed: {proc.stderr or proc.stdout}")
    raise RuntimeError(f"gdrive readonly download {file_id} exceeded retries")


def main() -> None:
    cloud = json.loads(Path("docs/results/scientific_audit/evidence/gdrive_cloud_inventory.json").read_text(encoding="utf-8"))
    mig = json.loads(Path("docs/results/scientific_audit/evidence/gdrive_migration_manifest.json").read_text(encoding="utf-8"))

    cf = cloud["files"]
    missing_rows = []
    size_mismatches = []
    in_cloud_count = 0

    for rec in mig["files"]:
        rp = Path(rec["remote_path"]).as_posix()
        rel = rp.split("DNT_Organoid_AI/", 1)[1] if "DNT_Organoid_AI/" in rp else rp
        if rel not in cf:
            missing_rows.append({
                "tier": rec["tier"],
                "dataset_id": rec["dataset_id"],
                "cloud_relative_path": rel,
                "remote_bytes": rec["remote_bytes"],
                "source_sha256": rec["source_sha256"],
            })
        else:
            in_cloud_count += 1
            c_size = int(cf[rel].get("size", 0))
            if c_size != int(rec["remote_bytes"]):
                size_mismatches.append({
                    "cloud_relative_path": rel,
                    "manifest_remote_bytes": int(rec["remote_bytes"]),
                    "cloud_bytes": c_size,
                })

    pd.DataFrame(missing_rows).to_csv("docs/results/scientific_audit/evidence/missing_in_cloud_files.csv", index=False)

    # Direct cloud download + SHA-256 + gunzip verification for GSE222509 active Stages 7B, 8A, 8C, 8D
    direct_cloud_tests: list[dict[str, Any]] = []
    targets = [
        "active/GSE222509/stage7b_differential_expression/deseq2_results.csv.gz",
        "active/GSE222509/stage8a_registry/condition_gene_response_registry.csv.gz",
        "active/GSE222509/stage8c_pathway/gsea_go_bp_results.csv.gz",
        "active/GSE222509/stage8d_evidence/chemical_gene_pathway_evidence.csv.gz",
    ]
    mig_by_rel = {}
    for rec in mig["files"]:
        rp = Path(rec["remote_path"]).as_posix()
        rel = rp.split("DNT_Organoid_AI/", 1)[1] if "DNT_Organoid_AI/" in rp else rp
        mig_by_rel[rel] = rec

    with tempfile.TemporaryDirectory(prefix="gdrive_cloud_direct_") as tmpd:
        for rel in targets:
            if rel not in cf:
                continue
            fid = cf[rel]["id"]
            rec = mig_by_rel[rel]
            dl_p = Path(tmpd) / Path(rel).name
            _download_from_cloud(fid, dl_p)
            dl_sha = compute_sha256(dl_p)
            gunzip_sha = compute_gunzip_sha256(dl_p) if rel.endswith(".gz") else dl_sha
            df_sample = pd.read_csv(dl_p, compression="gzip" if rel.endswith(".gz") else None, nrows=50)
            direct_cloud_tests.append({
                "cloud_relative_path": rel,
                "file_id": fid,
                "url": cf[rel]["url"],
                "remote_sha256_match": dl_sha == rec["remote_sha256"],
                "decompressed_source_sha256_match": gunzip_sha == rec["source_sha256"],
                "rows_loaded_from_cloud": int(len(df_sample)),
                "columns_count": int(len(df_sample.columns)),
            })

    report = {
        "total_expected_files": len(mig["files"]),
        "in_cloud_verified_count": in_cloud_count,
        "missing_in_cloud_count": len(missing_rows),
        "cloud_size_mismatches_count": len(size_mismatches),
        "duplicate_cloud_paths_count": len(cloud.get("duplicate_paths", [])),
        "size_mismatches": size_mismatches,
        "duplicate_paths": cloud.get("duplicate_paths", []),
        "direct_cloud_retrieval_tests": direct_cloud_tests,
        "local_cleanup_status": (
            "BLOCKED_PENDING_SECONDARY_BACKUP_TEAM_ACCESS_AND_OWNER_APPROVAL"
            if len(missing_rows) == 0 and len(size_mismatches) == 0
            else f"BLOCKED_{len(missing_rows)}_FILES_NOT_IN_CLOUD_AND_NO_SECONDARY_BACKUP"
        ),
    }
    Path("docs/results/scientific_audit/evidence/gdrive_cloud_verification_report.json").write_text(
        json.dumps(report, indent=2), encoding="utf-8"
    )
    print(json.dumps(report, indent=2))


if __name__ == "__main__":
    main()
