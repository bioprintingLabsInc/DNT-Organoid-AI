"""Resumable lossless migration of DNT-Organoid-AI scientific files to Google Drive.

Organizes G:\\My Drive\\DNT_Organoid_AI by tier (active, historical, superseded,
references, metadata, manifests), GEO accession, and analytical stage.
Verifies SHA-256 checksums for every file and NEVER deletes local files.
"""

from __future__ import annotations

from dataclasses import asdict
import json
from pathlib import Path
import sys
from typing import Any

import pandas as pd

REPO_ROOT = Path(__file__).resolve().parents[2]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from src.app.dashboard_data import load_governed_active_runs
from src.pipeline.remote_storage import GoogleDriveStorageManager


def _classify_run_file_stage(filename: str) -> str:
    fn = filename.lower()
    if "chemical_gene_pathway_evidence" in fn or fn.startswith("stage8d"):
        return "stage8d_evidence"
    if "gsea_" in fn or "statistically_eligible_universe" in fn or "stage8c" in fn:
        return "stage8c_pathway"
    if "coresponse" in fn or "stage8b" in fn:
        return "stage8b_coresponse"
    if "condition_gene_response_registry" in fn or "retained_non_entrez" in fn:
        return "stage8a_registry"
    if "deseq2_results" in fn or "limma" in fn or "excluded_genes_audit" in fn:
        return "stage7b_differential_expression"
    if "canonical_metadata" in fn or "qc" in fn or "harmoniz" in fn:
        return "stage6_qc_metadata"
    return "manifests"


def _infer_dataset_from_name(name: str) -> str:
    for part in name.replace("-", "_").split("_"):
        if part.upper().startswith("GSE") and part[3:].isdigit():
            return part.upper()
    return "UNASSIGNED"


def run_migration(gdrive_root: str | Path | None = None) -> dict[str, Any]:
    mgr = GoogleDriveStorageManager(gdrive_root=gdrive_root)
    if not mgr.is_available():
        raise RuntimeError(f"Google Drive root not accessible: {mgr.gdrive_root}")
    mgr.ensure_structure()

    manifest_json_p = REPO_ROOT / "docs/results/scientific_audit/evidence/gdrive_migration_manifest.json"
    manifest_csv_p = REPO_ROOT / "docs/results/scientific_audit/evidence/gdrive_migration_manifest.csv"

    existing_index: dict[str, dict[str, Any]] = {}
    if manifest_json_p.exists():
        try:
            prev = json.loads(manifest_json_p.read_text(encoding="utf-8"))
            for rec in prev.get("files", []):
                rel = str(Path(rec["remote_path"]).relative_to(mgr.gdrive_root)).replace("\\", "/")
                existing_index[rel] = rec
        except Exception:
            existing_index = {}

    gov = load_governed_active_runs(
        base_output_dir=REPO_ROOT / "outputs/runs",
        acceptance_register_path=REPO_ROOT / "docs/results/scientific_audit/FINAL_271_COMPARISON_ACCEPTANCE_REGISTER.csv",
        supersession_record_path=REPO_ROOT / "docs/results/scientific_audit/evidence/gse222509_supersession_record.json",
    )
    active_run_dirs: dict[str, list[Path]] = {}
    for r in gov["active_runs"]:
        ds = r["dataset_id"]
        active_run_dirs.setdefault(ds, []).append(Path(r["run_dir"]))
    # Include GSE63935 upstream DE run alongside its Stage 8C/8D COMPLETE recovery run
    gse63935_up = REPO_ROOT / "outputs/runs/RUN_20261202_213655_GSE63935_9e2bbdec"
    if gse63935_up.exists() and gse63935_up not in active_run_dirs.get("GSE63935", []):
        active_run_dirs.setdefault("GSE63935", []).append(gse63935_up)

    active_dir_set = {p.resolve() for plist in active_run_dirs.values() for p in plist}

    records: list[dict[str, Any]] = []

    def _migrate(local_f: Path, remote_d: Path, tier: str, ds_id: str, stage_folder: str) -> None:
        rec = mgr.copy_with_lossless_compression(
            local_file=local_f,
            remote_dir=remote_d,
            tier=tier,
            dataset_id=ds_id,
            stage_folder=stage_folder,
            existing_index=existing_index,
        )
        records.append(asdict(rec))

    # 1. Active governed runs by GEO accession and analytical stage
    for ds_id, dir_list in sorted(active_run_dirs.items()):
        seen_names: set[str] = set()
        for r_dir in dir_list:
            for f in sorted(r_dir.rglob("*")):
                if not f.is_file():
                    continue
                rel = str(f.relative_to(r_dir))
                if rel in seen_names:
                    continue
                seen_names.add(rel)
                stage_folder = _classify_run_file_stage(f.name)
                sub_rel = Path(rel).parent
                target_dir = mgr.gdrive_root / "active" / ds_id / stage_folder
                if str(sub_rel) != ".":
                    target_dir = target_dir / sub_rel
                _migrate(f, target_dir, "active", ds_id, stage_folder)

    # 2. Raw datasets (data/raw/<GEO>/...) -> active/<GEO>/raw/
    raw_root = REPO_ROOT / "data/raw"
    if raw_root.exists():
        for f in sorted(raw_root.rglob("*")):
            if not f.is_file():
                continue
            rel = f.relative_to(raw_root)
            ds_id = rel.parts[0] if len(rel.parts) > 1 and rel.parts[0].upper().startswith("GSE") else _infer_dataset_from_name(f.name)
            sub_rel = Path(*rel.parts[1:-1]) if len(rel.parts) > 2 else Path(".")
            target_dir = mgr.gdrive_root / "active" / ds_id / "raw"
            if str(sub_rel) != ".":
                target_dir = target_dir / sub_rel
            _migrate(f, target_dir, "active_raw", ds_id, "raw")

    # 3. References & Metadata
    for folder_name, local_dir in [("references", REPO_ROOT / "data/references"), ("metadata", REPO_ROOT / "data/metadata")]:
        if local_dir.exists():
            for f in sorted(local_dir.rglob("*")):
                if f.is_file():
                    rel = f.relative_to(local_dir)
                    target_dir = mgr.gdrive_root / folder_name
                    if str(rel.parent) != ".":
                        target_dir = target_dir / rel.parent
                    _migrate(f, target_dir, folder_name, _infer_dataset_from_name(f.name), folder_name)

    # 4. Superseded / test runs in outputs/runs
    runs_root = REPO_ROOT / "outputs/runs"
    if runs_root.exists():
        for r_dir in sorted(runs_root.iterdir()):
            if not r_dir.is_dir() or r_dir.resolve() in active_dir_set:
                continue
            ds_id = _infer_dataset_from_name(r_dir.name)
            for f in sorted(r_dir.rglob("*")):
                if not f.is_file():
                    continue
                rel = f.relative_to(r_dir)
                target_dir = mgr.gdrive_root / "superseded" / ds_id / r_dir.name
                if str(rel.parent) != ".":
                    target_dir = target_dir / rel.parent
                _migrate(f, target_dir, "superseded", ds_id, "superseded")

    # 5. Historical outputs/repaired_v2
    rep_root = REPO_ROOT / "outputs/repaired_v2"
    if rep_root.exists():
        for f in sorted(rep_root.rglob("*")):
            if not f.is_file():
                continue
            rel = f.relative_to(rep_root)
            ds_id = _infer_dataset_from_name(str(rel))
            target_dir = mgr.gdrive_root / "historical" / "repaired_v2"
            if str(rel.parent) != ".":
                target_dir = target_dir / rel.parent
            _migrate(f, target_dir, "historical", ds_id, "repaired_v2")

    # Summarize and save manifests
    df = pd.DataFrame(records)
    df.to_csv(manifest_csv_p, index=False)
    summary_by_tier = {}
    if not df.empty:
        for tier, grp in df.groupby("tier"):
            summary_by_tier[str(tier)] = {
                "files": int(len(grp)),
                "source_bytes": int(grp["source_bytes"].sum()),
                "remote_bytes": int(grp["remote_bytes"].sum()),
                "source_gb": round(float(grp["source_bytes"].sum()) / (1024**3), 3),
                "remote_gb": round(float(grp["remote_bytes"].sum()) / (1024**3), 3),
            }
    manifest_obj = {
        "gdrive_root": str(mgr.gdrive_root),
        "total_files": len(records),
        "total_source_bytes": int(df["source_bytes"].sum()) if not df.empty else 0,
        "total_remote_bytes": int(df["remote_bytes"].sum()) if not df.empty else 0,
        "total_source_gb": round(float(df["source_bytes"].sum()) / (1024**3), 3) if not df.empty else 0.0,
        "total_remote_gb": round(float(df["remote_bytes"].sum()) / (1024**3), 3) if not df.empty else 0.0,
        "local_files_deleted": False,
        "summary_by_tier": summary_by_tier,
        "files": records,
    }
    manifest_json_p.write_text(json.dumps(manifest_obj, indent=2), encoding="utf-8")

    # Copy manifests to Google Drive manifests/
    for mp in (manifest_json_p, manifest_csv_p):
        mgr.copy_with_lossless_compression(
            local_file=mp,
            remote_dir=mgr.gdrive_root / "manifests",
            tier="manifests",
            dataset_id="ALL",
            stage_folder="manifests",
            existing_index=None,
        )
    return manifest_obj


if __name__ == "__main__":
    res = run_migration()
    print(json.dumps({k: v for k, v in res.items() if k != "files"}, indent=2))
