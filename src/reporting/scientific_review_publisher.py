"""Publish human-readable, comparison-specific CSVs for active scientific review to Google Drive.

Creates uncompressed UTF-8 CSVs under ``DNT_Organoid_AI/Scientific_Review/<GSE>/``
directly via ``gdrive mutate upload`` from temporary storage so local disk usage stays minimal
and existing compressed ``.csv.gz`` archives remain untouched.
"""

from __future__ import annotations

import argparse
import csv
import gzip
import hashlib
import io
import json
import re
import shutil
import subprocess
import tempfile
import time
from collections import defaultdict
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

REPO_ROOT = Path(__file__).resolve().parents[2]
GDRIVE_ACTIVE = Path(r"G:\My Drive\DNT_Organoid_AI\active")
REGISTER_PATH = REPO_ROOT / "docs/results/scientific_audit/FINAL_271_COMPARISON_ACCEPTANCE_REGISTER.csv"
DEFAULT_INVENTORY_PATH = REPO_ROOT / "docs/results/scientific_audit/evidence/scientific_review_cloud_inventory.json"
DNT_ORGANOID_AI_ROOT_ID = "1-yznMG_ufKBIgqAyKOucoL8H1w4k6Eae"

STAGES: list[tuple[str, str, str]] = [
    ("stage7b", "stage7b_differential_expression/deseq2_results", "stage7b_differential_expression.csv"),
    ("stage8a", "stage8a_registry/condition_gene_response_registry", "stage8a_gene_response.csv"),
    ("stage8c_go", "stage8c_pathway/gsea_go_bp_results", "stage8c_go_bp_pathways.csv"),
    ("stage8c_kegg", "stage8c_pathway/gsea_kegg_results", "stage8c_kegg_pathways.csv"),
    ("stage8d", "stage8d_evidence/chemical_gene_pathway_evidence", "stage8d_chemical_gene_pathway_evidence.csv"),
]

NUMERIC_CHECK_COLS = (
    "log2_fold_change",
    "log2FoldChange",
    "logFC",
    "adjusted_p_value_bh",
    "padj",
    "adj.P.Val",
    "p_value",
    "pvalue",
    "P.Value",
    "NES",
    "FDR q-val",
    "p.adjust",
    "evidence_score",
)


def _sanitize_filename(name: str, max_len: int = 85) -> str:
    clean = re.sub(r"[^A-Za-z0-9._-]+", "_", name).strip("_")
    if len(clean) <= max_len:
        return clean
    digest = hashlib.sha1(name.encode("utf-8")).hexdigest()[:10]
    return f"{clean[: max_len - 11]}_{digest}"


def _compute_sha256(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def _run_gdrive(args: list[str], max_retries: int = 7) -> Any:
    delay = 2.0
    last_err = ""
    gdrive_exe = shutil.which("gdrive") or "gdrive"
    for attempt in range(max_retries):
        proc = subprocess.run(
            [gdrive_exe, *args],
            capture_output=True,
            text=True,
            encoding="utf-8",
            errors="replace",
        )
        if proc.returncode == 0:
            raw = proc.stdout.lstrip("\ufeff").strip()
            if not raw:
                return {}
            try:
                return json.loads(raw)
            except json.JSONDecodeError:
                m = re.search(r"\bID:\s*([A-Za-z0-9_-]+)", raw)
                if m:
                    return {"id": m.group(1), "raw": raw}
                return {"raw": raw}
        last_err = (proc.stderr or proc.stdout or "").strip()
        if any(
            tok in last_err.lower()
            for tok in (
                "ratelimit",
                "403",
                "429",
                "500",
                "502",
                "503",
                "bad gateway",
                "backend error",
                "wsarecv",
                "forcibly closed",
                "timeout",
                "no such host",
                "dial tcp",
                "connection reset",
                "eof",
                "tls",
                "temporary failure",
            )
        ):
            if any(tok in last_err.lower() for tok in ("ratelimit", "403", "429")):
                time.sleep(max(delay, 65.0))
            else:
                time.sleep(delay)
            delay *= 2
            continue
        raise RuntimeError(f"gdrive {' '.join(args)} failed: {last_err}")
    raise RuntimeError(f"gdrive {' '.join(args)} failed after {max_retries} retries: {last_err}")


def _ensure_folder(name: str, parent_id: str) -> str:
    items = _run_gdrive(["readonly", "ls", parent_id, "--max", "0", "--json"])
    for item in items:
        if item.get("name") == name and item.get("mimeType") == "application/vnd.google-apps.folder":
            return str(item["id"])
    created = _run_gdrive(["mutate", "mkdir", name, "--parent", parent_id, "--json"])
    if created.get("id"):
        return str(created["id"])
    items = _run_gdrive(["readonly", "ls", parent_id, "--max", "0", "--json"])
    for item in items:
        if item.get("name") == name and item.get("mimeType") == "application/vnd.google-apps.folder":
            return str(item["id"])
    raise RuntimeError(f"Failed to resolve created folder {name} under {parent_id}: {created}")


def _list_folder_files(folder_id: str) -> dict[str, dict[str, Any]]:
    items = _run_gdrive(["readonly", "ls", folder_id, "--max", "0", "--json"])
    return {
        str(item["name"]): item
        for item in items
        if item.get("mimeType") != "application/vnd.google-apps.folder"
    }


def _load_active_run_ids() -> dict[str, str]:
    ds_to_run: dict[str, str] = {}
    with open(REGISTER_PATH, encoding="utf-8") as f:
        for row in csv.DictReader(f):
            if row["acceptance_decision"] in ("ACCEPT", "ACCEPT_WITH_LIMITATIONS"):
                ds_to_run[row["dataset_id"]] = row["run_id"]
    return ds_to_run


def _find_source_file(ds: str, rel_stem: str, active_run_id: str | None = None) -> tuple[Path, bool]:
    basename = Path(rel_stem).name
    if active_run_id:
        for ext, is_gz in [(".csv", False), (".csv.gz", True)]:
            p = REPO_ROOT / "outputs" / "runs" / active_run_id / (basename + ext)
            if p.exists():
                return p, is_gz
    for ext, is_gz in [(".csv.gz", True), (".csv", False)]:
        p = GDRIVE_ACTIVE / ds / (rel_stem + ext)
        if p.exists():
            return p, is_gz
    for ext, is_gz in [(".csv.gz", True), (".csv", False)]:
        p = REPO_ROOT / "outputs" / ds / (rel_stem + ext)
        if p.exists():
            return p, is_gz
    raise FileNotFoundError(f"Missing active source file for {ds}/{rel_stem}")


def _verify_restricted_permissions(file_id: str) -> dict[str, Any]:
    perms = _run_gdrive(["readonly", "permissions", file_id, "--json"])
    perm_list = perms if isinstance(perms, list) else perms.get("permissions", [])
    is_public = any(p.get("type") == "anyone" for p in perm_list)
    if is_public:
        raise RuntimeError(f"SECURITY VIOLATION: File {file_id} has public 'anyone' permission!")
    return {
        "is_public": False,
        "permission_count": len(perm_list),
        "roles": sorted({str(p.get("role", "")) for p in perm_list}),
        "types": sorted({str(p.get("type", "")) for p in perm_list}),
    }


def _load_active_register() -> dict[str, set[str]]:
    ds_to_cids: dict[str, set[str]] = defaultdict(set)
    with open(REGISTER_PATH, encoding="utf-8") as f:
        for row in csv.DictReader(f):
            if row["acceptance_decision"] in ("ACCEPT", "ACCEPT_WITH_LIMITATIONS"):
                ds_to_cids[row["dataset_id"]].add(row["contrast_id"])
    return dict(ds_to_cids)


def _load_inventory(path: Path) -> dict[str, Any]:
    if path.exists():
        return json.loads(path.read_text(encoding="utf-8"))
    return {
        "generated_at": datetime.now(timezone.utc).isoformat(),
        "root_folder_name": "Scientific_Review",
        "root_folder_id": None,
        "datasets": {},
        "files": {},
    }


def _save_inventory(path: Path, inv: dict[str, Any]) -> None:
    inv["updated_at"] = datetime.now(timezone.utc).isoformat()
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_suffix(".json.tmp")
    tmp.write_text(json.dumps(inv, indent=2), encoding="utf-8")
    tmp.replace(path)


def _partition_stage_to_temp(
    src_path: Path,
    is_gz: bool,
    active_cids: set[str],
    stage_suffix: str,
    tmp_dir: Path,
) -> dict[str, dict[str, Any]]:
    """Stream source CSV(.gz) and write per-contrast_id uncompressed UTF-8 CSVs.

    Returns mapping: contrast_id -> metadata including local temp path, row_count, sha256,
    and numeric column checksum/sum for equivalence verification.
    """
    opener = (lambda p: gzip.open(p, "rt", encoding="utf-8", newline="")) if is_gz else (
        lambda p: open(p, "rt", encoding="utf-8", newline="")
    )

    writers: dict[str, tuple[Any, Any, Path]] = {}
    src_counts: dict[str, int] = defaultdict(int)
    src_numeric_sums: dict[str, dict[str, float]] = defaultdict(lambda: defaultdict(float))
    header: list[str] = []
    cid_idx: int | None = None
    numeric_indices: list[tuple[str, int]] = []

    try:
        with opener(src_path) as f:
            reader = csv.reader(f)
            header = next(reader, [])
            if not header:
                return {}
            for idx, col in enumerate(header):
                c = col.strip()
                if c in ("contrast_id", "comparison_id") and cid_idx is None:
                    cid_idx = idx
                if c in NUMERIC_CHECK_COLS:
                    numeric_indices.append((c, idx))

            if cid_idx is None:
                # Dataset-level file without contrast_id: write once and map to all active_cids
                out_name = stage_suffix
                out_path = tmp_dir / out_name
                fh = open(out_path, "w", encoding="utf-8", newline="")
                w = csv.writer(fh, lineterminator="\n")
                w.writerow(header)
                writers["__DATASET__"] = (fh, w, out_path)
                for row in reader:
                    w.writerow(row)
                    src_counts["__DATASET__"] += 1
                    for cname, nidx in numeric_indices:
                        if nidx < len(row) and row[nidx] not in ("", "NA", "NaN", "nan", "None"):
                            try:
                                val = float(row[nidx])
                                if val == val:  # exclude NaN
                                    src_numeric_sums["__DATASET__"][cname] += val
                            except ValueError:
                                pass
            else:
                for row in reader:
                    if cid_idx >= len(row):
                        continue
                    cid = row[cid_idx]
                    if cid not in active_cids:
                        continue
                    if cid not in writers:
                        safe_cid = _sanitize_filename(cid)
                        out_name = f"{safe_cid}__{stage_suffix}"
                        out_path = tmp_dir / out_name
                        fh = open(out_path, "w", encoding="utf-8", newline="")
                        w = csv.writer(fh, lineterminator="\n")
                        w.writerow(header)
                        writers[cid] = (fh, w, out_path)
                    writers[cid][1].writerow(row)
                    src_counts[cid] += 1
                    for cname, nidx in numeric_indices:
                        if nidx < len(row) and row[nidx] not in ("", "NA", "NaN", "nan", "None"):
                            try:
                                val = float(row[nidx])
                                if val == val:
                                    src_numeric_sums[cid][cname] += val
                            except ValueError:
                                pass
    finally:
        for fh, _, _ in writers.values():
            fh.close()

    # Verify written temp CSVs independently
    results: dict[str, dict[str, Any]] = {}
    for cid, (_, _, out_path) in writers.items():
        written_rows = 0
        written_sums: dict[str, float] = defaultdict(float)
        with open(out_path, "rt", encoding="utf-8", newline="") as vf:
            vreader = csv.reader(vf)
            vheader = next(vreader, [])
            if vheader != header:
                raise ValueError(f"Header mismatch in {out_path}")
            for vrow in vreader:
                written_rows += 1
                for cname, nidx in numeric_indices:
                    if nidx < len(vrow) and vrow[nidx] not in ("", "NA", "NaN", "nan", "None"):
                        try:
                            val = float(vrow[nidx])
                            if val == val:
                                written_sums[cname] += val
                        except ValueError:
                            pass

        if written_rows != src_counts[cid]:
            raise ValueError(f"Row count mismatch for {cid} ({out_path.name}): {written_rows} != {src_counts[cid]}")
        for cname, expected_sum in src_numeric_sums[cid].items():
            actual_sum = written_sums[cname]
            if abs(actual_sum - expected_sum) > 1e-9 * max(1.0, abs(expected_sum)):
                raise ValueError(
                    f"Numeric sum mismatch for {cid} {cname} ({out_path.name}): {actual_sum} != {expected_sum}"
                )

        results[cid] = {
            "local_path": out_path,
            "filename": out_path.name,
            "size_bytes": out_path.stat().st_size,
            "row_count": written_rows,
            "sha256": _compute_sha256(out_path),
            "numeric_sums": dict(written_sums),
        }
    return results


def publish_datasets(
    datasets: list[str],
    inventory_path: Path = DEFAULT_INVENTORY_PATH,
    verify_permissions: bool = True,
) -> dict[str, Any]:
    ds_to_cids = _load_active_register()
    ds_to_run = _load_active_run_ids()
    inv = _load_inventory(inventory_path)

    if not inv.get("root_folder_id"):
        inv["root_folder_id"] = _ensure_folder("Scientific_Review", DNT_ORGANOID_AI_ROOT_ID)
        _save_inventory(inventory_path, inv)
    sci_root_id = str(inv["root_folder_id"])

    for ds in datasets:
        if ds not in ds_to_cids:
            raise ValueError(f"Dataset {ds} has no active comparisons in register")
        active_cids = ds_to_cids[ds]
        ds_entry = inv["datasets"].setdefault(ds, {"folder_id": None, "active_comparisons": len(active_cids)})
        if not ds_entry.get("folder_id"):
            ds_entry["folder_id"] = _ensure_folder(ds, sci_root_id)
            _save_inventory(inventory_path, inv)
        ds_folder_id = str(ds_entry["folder_id"])
        existing_remote = _list_folder_files(ds_folder_id)

        print(f"[{ds}] Publishing {len(active_cids)} active comparisons (folder {ds_folder_id})...", flush=True)
        for stage_key, rel_stem, stage_suffix in STAGES:
            src_path, is_gz = _find_source_file(ds, rel_stem, ds_to_run.get(ds))
            with tempfile.TemporaryDirectory(prefix=f"dnt_sr_{ds}_{stage_key}_") as tmp_str:
                tmp_dir = Path(tmp_str)
                part_meta = _partition_stage_to_temp(src_path, is_gz, active_cids, stage_suffix, tmp_dir)

                for idx_f, (cid, meta) in enumerate(sorted(part_meta.items()), start=1):
                    fname = meta["filename"]
                    inv_key = f"{ds}/{stage_key}/{cid}"
                    existing_inv = inv["files"].get(inv_key)
                    if (
                        existing_inv
                        and existing_inv.get("sha256") == meta["sha256"]
                        and fname in existing_remote
                        and str(existing_remote[fname].get("size", "")) == str(meta["size_bytes"])
                    ):
                        # Already uploaded & verified
                        continue

                    if fname in existing_remote and str(existing_remote[fname].get("size", "")) == str(meta["size_bytes"]):
                        file_id = str(existing_remote[fname]["id"])
                    elif fname in existing_remote:
                        file_id = str(existing_remote[fname]["id"])
                        _run_gdrive(
                            [
                                "mutate",
                                "update",
                                file_id,
                                str(meta["local_path"]),
                                "--json",
                            ]
                        )
                        time.sleep(0.5)
                    else:
                        uploaded = _run_gdrive(
                            [
                                "mutate",
                                "upload",
                                str(meta["local_path"]),
                                "--parent",
                                ds_folder_id,
                                "--mime-type",
                                "text/csv",
                                "--json",
                            ]
                        )
                        if uploaded.get("id"):
                            file_id = str(uploaded["id"])
                        else:
                            refreshed = _list_folder_files(ds_folder_id)
                            if fname not in refreshed:
                                raise RuntimeError(f"Uploaded {fname} not found in {ds_folder_id}: {uploaded}")
                            file_id = str(refreshed[fname]["id"])
                        time.sleep(0.5)

                    perm_info = _verify_restricted_permissions(file_id) if verify_permissions else {"is_public": False}
                    inv["files"][inv_key] = {
                        "dataset_id": ds,
                        "stage": stage_key,
                        "contrast_id": cid,
                        "filename": fname,
                        "id": file_id,
                        "url": f"https://drive.google.com/file/d/{file_id}/view",
                        "size_bytes": meta["size_bytes"],
                        "row_count": meta["row_count"],
                        "sha256": meta["sha256"],
                        "numeric_sums": meta["numeric_sums"],
                        "source_file": str(src_path),
                        "permissions": perm_info,
                    }
                    if idx_f % 20 == 0:
                        _save_inventory(inventory_path, inv)
                _save_inventory(inventory_path, inv)
        print(f"[{ds}] Done.", flush=True)

    return inv


def main() -> None:
    parser = argparse.ArgumentParser(description="Publish readable CSVs for DNT active scientific review.")
    parser.add_argument("--datasets", nargs="*", help="Specific GSE accessions to publish.")
    parser.add_argument("--all-active", action="store_true", help="Publish all 25 active datasets.")
    parser.add_argument("--inventory", type=Path, default=DEFAULT_INVENTORY_PATH)
    parser.add_argument("--skip-per-file-permissions", action="store_true", help="Skip per-file permission API call (verify via folder audit instead).")
    args = parser.parse_args()

    ds_to_cids = _load_active_register()
    if args.all_active:
        targets = sorted(ds_to_cids.keys())
    elif args.datasets:
        targets = args.datasets
    else:
        raise SystemExit("Specify --datasets <GSE...> or --all-active")

    publish_datasets(targets, inventory_path=args.inventory, verify_permissions=not args.skip_per_file_permissions)


if __name__ == "__main__":
    main()
