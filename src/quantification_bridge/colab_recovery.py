"""Permanent runtime-reset recovery, preflight checks, and atomic Drive checkpoints for Colab."""

from __future__ import annotations

import datetime
import gzip
import hashlib
import json
import os
import shutil
import subprocess
import tarfile
import time
from pathlib import Path
from typing import Any, Callable, Dict, Iterable, List, Optional, Sequence, Tuple

STAR_REQUIRED_INDEX_FILES: tuple[str, ...] = (
    "Genome",
    "SA",
    "SAindex",
    "chrLength.txt",
    "chrName.txt",
    "chrStart.txt",
    "genomeParameters.txt",
)

DEFAULT_REQUIRED_TOOLS: tuple[str, ...] = (
    "fastp",
    "STAR",
    "samtools",
    "featureCounts",
    "infer_experiment.py",
)

REQUIRED_SAMPLE_COMPLETE_OPS: tuple[str, ...] = (
    "fastp",
    "star_align",
    "samtools_index",
    "rseqc",
)


def file_digest(path: str | Path, algo: str = "sha256", chunk_size: int = 8 * 1024 * 1024) -> str:
    """Compute a streaming cryptographic digest (sha256, md5, etc.) of a file."""
    digest = hashlib.new(algo)
    with open(path, "rb") as handle:
        while True:
            chunk = handle.read(chunk_size)
            if not chunk:
                break
            digest.update(chunk)
    return digest.hexdigest()


def sha256_file(path: str | Path, chunk_size: int = 8 * 1024 * 1024) -> str:
    """Compute SHA-256 hex digest of a file in streaming chunks."""
    return file_digest(path, algo="sha256", chunk_size=chunk_size)


def _detect_ram_gb() -> tuple[Optional[float], Optional[float]]:
    """Return (total_ram_gb, available_ram_gb) on Linux/Windows where available."""
    meminfo = Path("/proc/meminfo")
    if meminfo.exists():
        total_kb: Optional[int] = None
        avail_kb: Optional[int] = None
        for line in meminfo.read_text(encoding="utf-8", errors="ignore").splitlines():
            if line.startswith("MemTotal:"):
                total_kb = int(line.split()[1])
            elif line.startswith("MemAvailable:"):
                avail_kb = int(line.split()[1])
        total_gb = round(total_kb / (1024 * 1024), 2) if total_kb is not None else None
        avail_gb = round(avail_kb / (1024 * 1024), 2) if avail_kb is not None else None
        return total_gb, avail_gb

    try:
        import psutil  # type: ignore

        vm = psutil.virtual_memory()
        return round(vm.total / (1024 ** 3), 2), round(vm.available / (1024 ** 3), 2)
    except Exception:
        pass

    if os.name == "nt":
        try:
            import ctypes

            class MEMORYSTATUSEX(ctypes.Structure):
                _fields_ = [
                    ("dwLength", ctypes.c_ulong),
                    ("dwMemoryLoad", ctypes.c_ulong),
                    ("ullTotalPhys", ctypes.c_ulonglong),
                    ("ullAvailPhys", ctypes.c_ulonglong),
                    ("ullTotalPageFile", ctypes.c_ulonglong),
                    ("ullAvailPageFile", ctypes.c_ulonglong),
                    ("ullTotalVirtual", ctypes.c_ulonglong),
                    ("ullAvailVirtual", ctypes.c_ulonglong),
                    ("ullAvailExtendedVirtual", ctypes.c_ulonglong),
                ]

            stat = MEMORYSTATUSEX()
            stat.dwLength = ctypes.sizeof(MEMORYSTATUSEX)
            if ctypes.windll.kernel32.GlobalMemoryStatusEx(ctypes.byref(stat)):
                return (
                    round(stat.ullTotalPhys / (1024 ** 3), 2),
                    round(stat.ullAvailPhys / (1024 ** 3), 2),
                )
        except Exception:
            pass

    return None, None


def verify_required_executables(
    required_tools: Optional[Sequence[str]] = None,
    search_dirs: Optional[Sequence[str | Path]] = None,
) -> Dict[str, Any]:
    """Verify that required bioinformatics executables are present on PATH or search_dirs."""
    tools = list(required_tools) if required_tools is not None else list(DEFAULT_REQUIRED_TOOLS)
    extra_path = os.pathsep.join(str(d) for d in (search_dirs or ()) if Path(d).exists())
    effective_path = (
        f"{extra_path}{os.pathsep}{os.environ.get('PATH', '')}"
        if extra_path
        else os.environ.get("PATH", "")
    )

    found: Dict[str, str] = {}
    missing: List[str] = []
    for tool in tools:
        resolved = shutil.which(tool, path=effective_path)
        if resolved:
            found[tool] = resolved
        else:
            missing.append(tool)

    return {
        "ok": len(missing) == 0,
        "found": found,
        "missing": missing,
    }


def verify_star_index_integrity(index_dir: str | Path) -> Dict[str, Any]:
    """Verify that a STAR genome index directory contains all required non-empty files."""
    root = Path(index_dir)
    if not root.exists() or not root.is_dir():
        return {
            "ok": False,
            "index_dir": str(root),
            "missing_files": list(STAR_REQUIRED_INDEX_FILES),
            "empty_files": [],
            "total_bytes": 0,
        }

    missing_files: List[str] = []
    empty_files: List[str] = []
    total_bytes = 0
    for name in STAR_REQUIRED_INDEX_FILES:
        fpath = root / name
        if not fpath.is_file():
            missing_files.append(name)
        else:
            size = fpath.stat().st_size
            if size <= 0:
                empty_files.append(name)
            total_bytes += size

    return {
        "ok": len(missing_files) == 0 and len(empty_files) == 0,
        "index_dir": str(root),
        "missing_files": missing_files,
        "empty_files": empty_files,
        "total_bytes": total_bytes,
    }


def preflight_system_check(
    work_path: str | Path,
    min_ram_gb: float = 32.0,
    min_avail_ram_gb: Optional[float] = None,
    min_disk_gb: float = 50.0,
    required_tools: Optional[Sequence[str]] = None,
    search_dirs: Optional[Sequence[str | Path]] = None,
    strict: bool = True,
    ram_total_gb_override: Optional[float] = None,
    ram_avail_gb_override: Optional[float] = None,
    disk_free_gb_override: Optional[float] = None,
) -> Dict[str, Any]:
    """Check total & available RAM, CPU threads, disk space, and executables before heavy steps."""
    target = Path(work_path)
    target.mkdir(parents=True, exist_ok=True)

    detected_total_ram, detected_avail_ram = _detect_ram_gb()
    total_ram_gb = ram_total_gb_override if ram_total_gb_override is not None else detected_total_ram
    avail_ram_gb = (
        ram_avail_gb_override
        if ram_avail_gb_override is not None
        else (detected_avail_ram if ram_total_gb_override is None else ram_total_gb_override)
    )

    disk_free_gb = (
        float(disk_free_gb_override)
        if disk_free_gb_override is not None
        else round(shutil.disk_usage(target).free / (1024 ** 3), 2)
    )
    cpu_threads = os.cpu_count() or 1

    tool_status = (
        verify_required_executables(required_tools=required_tools, search_dirs=search_dirs)
        if required_tools
        else {"ok": True, "found": {}, "missing": []}
    )

    failures: List[str] = []
    if total_ram_gb is None:
        failures.append("Unable to detect total system RAM.")
    elif total_ram_gb < min_ram_gb:
        failures.append(
            f"Insufficient total RAM: {total_ram_gb:.2f} GiB detected < {min_ram_gb:.2f} GiB required."
        )

    if min_avail_ram_gb is not None:
        if avail_ram_gb is None:
            failures.append("Unable to detect available system RAM.")
        elif avail_ram_gb < min_avail_ram_gb:
            failures.append(
                f"Insufficient available RAM: {avail_ram_gb:.2f} GiB free < {min_avail_ram_gb:.2f} GiB required."
            )

    if disk_free_gb < min_disk_gb:
        failures.append(
            f"Insufficient free disk space at {target}: {disk_free_gb:.2f} GiB < {min_disk_gb:.2f} GiB required."
        )

    if not tool_status["ok"]:
        failures.append(f"Missing required executables: {', '.join(tool_status['missing'])}")

    result = {
        "ok": len(failures) == 0,
        "ram_total_gb": total_ram_gb,
        "ram_available_gb": avail_ram_gb,
        "cpu_threads": cpu_threads,
        "disk_free_gb": disk_free_gb,
        "missing_tools": tool_status["missing"],
        "found_tools": tool_status["found"],
        "failures": failures,
    }

    if strict and failures:
        raise RuntimeError("Preflight check failed: " + " | ".join(failures))
    return result


def check_drive_storage_capacity(
    drive_path: str | Path,
    pending_samples_count: int,
    estimated_gb_per_sample: float = 10.0,
    reserve_gb: float = 5.0,
    free_gb_override: Optional[float] = None,
    strict: bool = True,
) -> Dict[str, Any]:
    """Verify Google Drive free capacity against projected cumulative storage for remaining samples."""
    target = Path(drive_path)
    target.mkdir(parents=True, exist_ok=True)
    free_gb = (
        float(free_gb_override)
        if free_gb_override is not None
        else round(shutil.disk_usage(target).free / (1024 ** 3), 2)
    )
    projected_gb = round(max(0, pending_samples_count) * estimated_gb_per_sample + reserve_gb, 2)
    ok = free_gb >= projected_gb
    msg = (
        f"Drive free space {free_gb:.2f} GiB vs projected requirement {projected_gb:.2f} GiB "
        f"({pending_samples_count} pending sample(s) * {estimated_gb_per_sample:.1f} GiB + {reserve_gb:.1f} GiB reserve)."
    )
    if strict and not ok:
        raise RuntimeError(f"Insufficient Google Drive storage capacity: {msg}")
    return {
        "ok": ok,
        "drive_free_gb": free_gb,
        "projected_required_gb": projected_gb,
        "pending_samples_count": pending_samples_count,
        "message": msg,
    }


def atomic_write_json(path: str | Path, payload: Dict[str, Any]) -> Dict[str, Any]:
    """Write JSON atomically using a temporary file and os.replace, returning size and sha256."""
    target = Path(path)
    target.parent.mkdir(parents=True, exist_ok=True)
    tmp = target.with_name(target.name + ".tmp")
    with open(tmp, "w", encoding="utf-8") as handle:
        json.dump(payload, handle, indent=2, sort_keys=False)
        handle.flush()
        os.fsync(handle.fileno())
    os.replace(tmp, target)
    return {
        "path": str(target),
        "size_bytes": target.stat().st_size,
        "sha256": sha256_file(target),
    }


def atomic_copy_to_drive(
    src: str | Path,
    dst: str | Path,
    compute_sha256: bool = True,
    chunk_size: int = 8 * 1024 * 1024,
) -> Dict[str, Any]:
    """Copy a file atomically to persistent or local storage, computing size_bytes and optional SHA-256."""
    src_path = Path(src)
    dst_path = Path(dst)
    if not src_path.is_file():
        raise FileNotFoundError(f"Source file does not exist: {src_path}")

    dst_path.parent.mkdir(parents=True, exist_ok=True)
    tmp_path = dst_path.with_name(dst_path.name + ".tmp")
    digest = hashlib.sha256() if compute_sha256 else None
    size_bytes = 0

    with open(src_path, "rb") as fin, open(tmp_path, "wb") as fout:
        while True:
            chunk = fin.read(chunk_size)
            if not chunk:
                break
            fout.write(chunk)
            if digest is not None:
                digest.update(chunk)
            size_bytes += len(chunk)
        fout.flush()
        os.fsync(fout.fileno())

    os.replace(tmp_path, dst_path)
    return {
        "path": str(dst_path),
        "size_bytes": size_bytes,
        "sha256": digest.hexdigest() if digest is not None else None,
    }


def load_sample_checkpoint(ckpt_path: str | Path, sample_id: Optional[str] = None) -> Dict[str, Any]:
    """Load a production sample checkpoint JSON or initialize an empty schema."""
    path = Path(ckpt_path)
    if path.is_file():
        try:
            data = json.loads(path.read_text(encoding="utf-8"))
            if isinstance(data, dict):
                if sample_id and not data.get("gsm_accession"):
                    data["gsm_accession"] = sample_id
                data.setdefault("ops", {})
                return data
        except Exception:
            pass
    return {
        "gsm_accession": sample_id,
        "ops": {},
        "updated_at": datetime.datetime.now(datetime.timezone.utc).isoformat(),
    }


def save_sample_checkpoint(ckpt_path: str | Path, ckpt: Dict[str, Any]) -> Dict[str, Any]:
    """Persist a production sample checkpoint JSON atomically with updated timestamp."""
    ckpt["updated_at"] = datetime.datetime.now(datetime.timezone.utc).isoformat()
    return atomic_write_json(ckpt_path, ckpt)


def _resolve_artifact_path(path_key: str, drive_root: Optional[Path]) -> Path:
    p = Path(path_key)
    if p.is_absolute() or drive_root is None:
        return p
    return drive_root / p


def _default_bam_check(bam_path: Path) -> bool:
    return subprocess.run(["samtools", "quickcheck", str(bam_path)], capture_output=True).returncode == 0


def verify_drive_op(
    ckpt: Dict[str, Any],
    op_name: str,
    expected_paths: Optional[Sequence[str | Path]] = None,
    drive_root: Optional[str | Path] = None,
    verify_hash: bool = True,
    check_bam: bool = False,
    bam_check_fn: Optional[Callable[[Path], bool]] = None,
) -> bool:
    """Verify an operation in the production checkpoint schema (`files` and/or `artifacts`)."""
    rec = ckpt.get("ops", {}).get(op_name)
    if not isinstance(rec, dict):
        return False

    status = rec.get("status")
    if status is not None and status != "done":
        return False

    d_root = Path(drive_root) if drive_root is not None else None
    files_meta: Dict[str, Any] = {}
    if isinstance(rec.get("files"), dict):
        files_meta.update(rec["files"])
    if isinstance(rec.get("artifacts"), dict):
        files_meta.update(rec["artifacts"])

    paths_to_check: List[Path] = []
    if expected_paths is not None:
        paths_to_check = [Path(p) for p in expected_paths]
    elif files_meta:
        paths_to_check = [_resolve_artifact_path(k, d_root) for k in files_meta.keys()]
    else:
        return status == "done"

    if not paths_to_check:
        return False

    checker = bam_check_fn or _default_bam_check

    for p in paths_to_check:
        if not p.is_file() or p.stat().st_size == 0:
            return False

        # Match metadata by exact string, normalized path, or relative-to-drive_root key
        meta = files_meta.get(str(p))
        if meta is None and d_root is not None:
            try:
                rel = os.path.relpath(p, d_root).replace("\\", "/")
                meta = files_meta.get(rel)
            except ValueError:
                meta = None
        if meta is None:
            for k, v in files_meta.items():
                if Path(k).name == p.name and _resolve_artifact_path(k, d_root) == p:
                    meta = v
                    break

        if isinstance(meta, dict):
            expected_size = meta.get("size_bytes")
            if expected_size is not None and p.stat().st_size != int(expected_size):
                return False
            expected_sha = meta.get("sha256")
            if verify_hash and expected_sha and sha256_file(p) != expected_sha:
                return False

        if check_bam and p.suffix == ".bam":
            if not checker(p):
                return False

    return True


def verify_sample_complete(
    ckpt: Dict[str, Any],
    expected_paths_by_op: Dict[str, Sequence[str | Path]],
    drive_root: Optional[str | Path] = None,
    verify_hash: bool = True,
    bam_check_fn: Optional[Callable[[Path], bool]] = None,
) -> Tuple[bool, List[str], List[str]]:
    """Verify all required operations and their actual Drive files, sizes, hashes, and BAM integrity."""
    verified_ops: List[str] = []
    missing_or_invalid_ops: List[str] = []
    for op_name in REQUIRED_SAMPLE_COMPLETE_OPS:
        exp_paths = expected_paths_by_op.get(op_name)
        ok = verify_drive_op(
            ckpt=ckpt,
            op_name=op_name,
            expected_paths=exp_paths,
            drive_root=drive_root,
            verify_hash=verify_hash,
            check_bam=(op_name == "star_align"),
            bam_check_fn=bam_check_fn,
        )
        if ok:
            verified_ops.append(op_name)
        else:
            missing_or_invalid_ops.append(op_name)
    return len(missing_or_invalid_ops) == 0, verified_ops, missing_or_invalid_ops


def _validate_gzip_fastq_file(path: Path) -> bool:
    """Verify a .fastq.gz file is readable gzip and begins with a FASTQ '@' header."""
    if not path.is_file() or path.stat().st_size == 0:
        return False
    try:
        with gzip.open(path, "rt", encoding="utf-8", errors="strict") as handle:
            first_line = handle.readline()
            return first_line.startswith("@")
    except Exception:
        return False


def discover_legacy_trimmed_fastqs(
    drive_root: str | Path,
    sample_id: str,
) -> Optional[Tuple[Path, Path]]:
    """Discover manually saved or legacy trimmed R1/R2 FASTQs on Drive without repeating fastp."""
    d_root = Path(drive_root)
    candidate_dirs = [
        d_root / "trimmed_fastq" / sample_id,
        d_root / "fastq_trimmed" / sample_id,
        d_root / "fastq_trimmed",
        d_root / "fastp" / sample_id,
    ]
    for cdir in candidate_dirs:
        if not cdir.is_dir():
            continue
        files = sorted(
            p for p in cdir.iterdir()
            if p.is_file() and not p.name.endswith(".tmp") and (p.name.endswith(".fastq.gz") or p.name.endswith(".fq.gz"))
        )
        if cdir.name != sample_id:
            files = [p for p in files if sample_id in p.name]
        r1 = next(
            (p for p in files if any(tok in p.name for tok in ("_R1", ".R1", "_1.trimmed", "_1.fastq", "_1.fq", "_trimmed_R1"))),
            None,
        )
        r2 = next(
            (p for p in files if any(tok in p.name for tok in ("_R2", ".R2", "_2.trimmed", "_2.fastq", "_2.fq", "_trimmed_R2")) and p != r1),
            None,
        )
        if r1 is not None and r2 is not None:
            return r1, r2
    return None


def preserve_trimmed_fastqs_to_drive(
    trimmed_r1: str | Path,
    trimmed_r2: str | Path,
    drive_trimmed_dir: str | Path,
    drive_root: str | Path,
    sample_id: str,
    ckpt: Optional[Dict[str, Any]] = None,
    ckpt_path: Optional[str | Path] = None,
) -> Dict[str, Any]:
    """Atomically back up trimmed paired FASTQs to Drive and record verified metadata in checkpoint."""
    d_dir = Path(drive_trimmed_dir)
    d_dir.mkdir(parents=True, exist_ok=True)

    dst_r1 = d_dir / f"{sample_id}_trimmed_R1.fastq.gz"
    dst_r2 = d_dir / f"{sample_id}_trimmed_R2.fastq.gz"

    info_r1 = atomic_copy_to_drive(trimmed_r1, dst_r1, compute_sha256=True)
    info_r2 = atomic_copy_to_drive(trimmed_r2, dst_r2, compute_sha256=True)

    trimmed_files = {
        str(dst_r1): {"size_bytes": info_r1["size_bytes"], "sha256": info_r1["sha256"]},
        str(dst_r2): {"size_bytes": info_r2["size_bytes"], "sha256": info_r2["sha256"]},
    }

    if ckpt is not None:
        fastp_op = ckpt.setdefault("ops", {}).setdefault(
            "fastp",
            {"completed_at": datetime.datetime.now(datetime.timezone.utc).isoformat()},
        )
        fastp_op["status"] = "done"
        fastp_op.setdefault("files", {}).update(trimmed_files)
        fastp_op["trimmed_fastq_files"] = trimmed_files
        if ckpt_path is not None:
            save_sample_checkpoint(ckpt_path, ckpt)

    return trimmed_files


def _verify_local_pair(
    local_r1: Path,
    local_r2: Path,
    meta_r1: Optional[Dict[str, Any]] = None,
    meta_r2: Optional[Dict[str, Any]] = None,
    verify_hash: bool = True,
) -> bool:
    if not (local_r1.is_file() and local_r2.is_file()):
        return False
    if local_r1.stat().st_size == 0 or local_r2.stat().st_size == 0:
        return False

    if meta_r1 is not None:
        if meta_r1.get("size_bytes") is not None and local_r1.stat().st_size != int(meta_r1["size_bytes"]):
            return False
        if verify_hash and meta_r1.get("sha256") and sha256_file(local_r1) != meta_r1["sha256"]:
            return False

    if meta_r2 is not None:
        if meta_r2.get("size_bytes") is not None and local_r2.stat().st_size != int(meta_r2["size_bytes"]):
            return False
        if verify_hash and meta_r2.get("sha256") and sha256_file(local_r2) != meta_r2["sha256"]:
            return False

    return True


def _extract_trimmed_entries_from_ckpt(
    ckpt: Dict[str, Any],
    drive_root: Path,
) -> Optional[Tuple[Tuple[Path, Dict[str, Any]], Tuple[Path, Dict[str, Any]]]]:
    fastp_op = ckpt.get("ops", {}).get("fastp", {})
    if not isinstance(fastp_op, dict):
        return None

    candidates: Dict[str, Any] = {}
    for key in ("trimmed_fastq_files", "trimmed_fastq_drive_artifacts", "files", "artifacts"):
        mapping = fastp_op.get(key)
        if isinstance(mapping, dict):
            for k, v in mapping.items():
                if any(tok in k for tok in ("trimmed_R1", "trimmed_R2", "_R1.trimmed", "_R2.trimmed")):
                    candidates[k] = v

    r1_entry = next(((k, v) for k, v in candidates.items() if "R1" in Path(k).name), None)
    r2_entry = next(((k, v) for k, v in candidates.items() if "R2" in Path(k).name and k != (r1_entry[0] if r1_entry else "")), None)
    if r1_entry is None or r2_entry is None:
        return None

    return (
        (_resolve_artifact_path(r1_entry[0], drive_root), r1_entry[1] if isinstance(r1_entry[1], dict) else {}),
        (_resolve_artifact_path(r2_entry[0], drive_root), r2_entry[1] if isinstance(r2_entry[1], dict) else {}),
    )


def recover_trimmed_fastqs_from_drive(
    ckpt: Dict[str, Any],
    drive_root: str | Path,
    local_trimmed_r1: str | Path,
    local_trimmed_r2: str | Path,
    sample_id: Optional[str] = None,
    ckpt_path: Optional[str | Path] = None,
    verify_hash: bool = True,
) -> bool:
    """Reuse valid local trimmed FASTQs or recover & migrate from Drive/legacy trimmed_fastq/."""
    local_r1 = Path(local_trimmed_r1)
    local_r2 = Path(local_trimmed_r2)
    d_root = Path(drive_root)
    sid = sample_id or ckpt.get("gsm_accession") or ckpt.get("sample_id") or ""

    entries = _extract_trimmed_entries_from_ckpt(ckpt, d_root)

    # 1. Reuse existing valid local trimmed FASTQs if present and verified
    if entries is not None:
        (drive_r1, meta_r1), (drive_r2, meta_r2) = entries
        if _verify_local_pair(local_r1, local_r2, meta_r1, meta_r2, verify_hash=verify_hash):
            return True
    elif local_r1.is_file() and local_r2.is_file():
        if _validate_gzip_fastq_file(local_r1) and _validate_gzip_fastq_file(local_r2):
            return True

    # 2. Backward-compatible discovery of manual/legacy trimmed_fastq/<sample_id>/ on Drive
    if entries is None and sid:
        legacy = discover_legacy_trimmed_fastqs(d_root, sid)
        if legacy is not None:
            leg_r1, leg_r2 = legacy
            if _validate_gzip_fastq_file(leg_r1) and _validate_gzip_fastq_file(leg_r2):
                meta_r1 = {"size_bytes": leg_r1.stat().st_size, "sha256": sha256_file(leg_r1)}
                meta_r2 = {"size_bytes": leg_r2.stat().st_size, "sha256": sha256_file(leg_r2)}
                fastp_op = ckpt.setdefault("ops", {}).setdefault(
                    "fastp",
                    {"completed_at": datetime.datetime.now(datetime.timezone.utc).isoformat()},
                )
                fastp_op["status"] = "done"
                migrated = {str(leg_r1): meta_r1, str(leg_r2): meta_r2}
                fastp_op.setdefault("files", {}).update(migrated)
                fastp_op["trimmed_fastq_files"] = migrated
                fastp_op["migrated_from_legacy"] = True
                if ckpt_path is not None:
                    save_sample_checkpoint(ckpt_path, ckpt)
                entries = ((leg_r1, meta_r1), (leg_r2, meta_r2))

    if entries is None:
        return False

    (drive_r1, meta_r1), (drive_r2, meta_r2) = entries
    if not (drive_r1.is_file() and drive_r2.is_file()):
        return False

    for d_path, meta in ((drive_r1, meta_r1), (drive_r2, meta_r2)):
        if meta.get("size_bytes") is not None and d_path.stat().st_size != int(meta["size_bytes"]):
            return False
        if verify_hash and meta.get("sha256") and sha256_file(d_path) != meta["sha256"]:
            return False

    copy_r1 = atomic_copy_to_drive(drive_r1, local_r1, compute_sha256=verify_hash)
    copy_r2 = atomic_copy_to_drive(drive_r2, local_r2, compute_sha256=verify_hash)

    # Verify copied local FASTQ checksums match the persisted checkpoint
    if verify_hash:
        if meta_r1.get("sha256") and copy_r1["sha256"] != meta_r1["sha256"]:
            local_r1.unlink(missing_ok=True)
            return False
        if meta_r2.get("sha256") and copy_r2["sha256"] != meta_r2["sha256"]:
            local_r2.unlink(missing_ok=True)
            return False

    return _verify_local_pair(local_r1, local_r2, meta_r1, meta_r2, verify_hash=verify_hash)


def extract_tar_with_progress(
    archive_path: str | Path,
    target_dir: str | Path,
    compression: str = "auto",
    progress_callback: Optional[Callable[[int, int, str], None]] = None,
    update_interval_s: float = 2.0,
) -> Dict[str, Any]:
    """Extract a tar/tar.gz/tar.bz2 archive while reporting continuous progress."""
    arch = Path(archive_path)
    if not arch.is_file():
        raise FileNotFoundError(f"Archive not found: {arch}")

    dest = Path(target_dir)
    dest.mkdir(parents=True, exist_ok=True)

    mode = "r:*" if compression == "auto" else f"r:{compression}"
    archive_bytes = arch.stat().st_size
    extracted_files = 0
    extracted_bytes = 0
    last_emit = 0.0

    with tarfile.open(arch, mode) as tf:
        for member in tf:
            tf.extract(member, path=dest)
            if member.isfile():
                extracted_files += 1
                extracted_bytes += member.size
            now = time.monotonic()
            if progress_callback and (now - last_emit >= update_interval_s):
                progress_callback(extracted_files, extracted_bytes, member.name)
                last_emit = now

    if progress_callback:
        progress_callback(extracted_files, extracted_bytes, "complete")

    return {
        "archive_path": str(arch),
        "target_dir": str(dest),
        "archive_bytes": archive_bytes,
        "extracted_files": extracted_files,
        "extracted_bytes": extracted_bytes,
    }
