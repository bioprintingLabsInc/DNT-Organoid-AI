"""Permanent runtime-reset recovery, preflight checks, and atomic Drive checkpoints for Colab."""

from __future__ import annotations

import hashlib
import json
import os
import shutil
import tarfile
import time
from pathlib import Path
from typing import Any, Callable, Dict, Iterable, List, Optional, Sequence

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


def sha256_file(path: str | Path, chunk_size: int = 8 * 1024 * 1024) -> str:
    """Compute SHA-256 hex digest of a file in streaming chunks."""
    digest = hashlib.sha256()
    with open(path, "rb") as handle:
        while True:
            chunk = handle.read(chunk_size)
            if not chunk:
                break
            digest.update(chunk)
    return digest.hexdigest()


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
    min_disk_gb: float = 50.0,
    required_tools: Optional[Sequence[str]] = None,
    search_dirs: Optional[Sequence[str | Path]] = None,
    strict: bool = True,
    ram_total_gb_override: Optional[float] = None,
    disk_free_gb_override: Optional[float] = None,
) -> Dict[str, Any]:
    """Check available RAM, CPU threads, disk space, and optional executables before heavy steps."""
    target = Path(work_path)
    target.mkdir(parents=True, exist_ok=True)

    detected_total_ram, detected_avail_ram = _detect_ram_gb()
    total_ram_gb = ram_total_gb_override if ram_total_gb_override is not None else detected_total_ram
    avail_ram_gb = ram_total_gb_override if ram_total_gb_override is not None else detected_avail_ram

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
        failures.append("Unable to detect system RAM.")
    elif total_ram_gb < min_ram_gb:
        failures.append(
            f"Insufficient total RAM: {total_ram_gb:.2f} GiB detected < {min_ram_gb:.2f} GiB required."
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


def atomic_write_json(path: str | Path, payload: Dict[str, Any]) -> Path:
    """Write JSON atomically using a temporary file and os.replace."""
    target = Path(path)
    target.parent.mkdir(parents=True, exist_ok=True)
    tmp = target.with_suffix(target.suffix + ".tmp")
    with open(tmp, "w", encoding="utf-8") as handle:
        json.dump(payload, handle, indent=2, sort_keys=False)
        handle.flush()
        os.fsync(handle.fileno())
    os.replace(tmp, target)
    return target


def atomic_copy_to_drive(
    src: str | Path,
    dst: str | Path,
    compute_sha256: bool = True,
    chunk_size: int = 8 * 1024 * 1024,
) -> Dict[str, Any]:
    """Copy a file atomically to persistent storage, computing size_bytes and optional SHA-256."""
    src_path = Path(src)
    dst_path = Path(dst)
    if not src_path.is_file():
        raise FileNotFoundError(f"Source file does not exist: {src_path}")

    dst_path.parent.mkdir(parents=True, exist_ok=True)
    tmp_path = dst_path.with_suffix(dst_path.suffix + ".tmp")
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
    """Load a sample checkpoint JSON or initialize an empty schema."""
    path = Path(ckpt_path)
    if path.is_file():
        try:
            data = json.loads(path.read_text(encoding="utf-8"))
            if isinstance(data, dict):
                data.setdefault("ops", {})
                return data
        except Exception:
            pass
    return {
        "sample_id": sample_id,
        "ops": {},
        "updated_at": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
    }


def save_sample_checkpoint(ckpt_path: str | Path, ckpt: Dict[str, Any]) -> Path:
    """Persist a sample checkpoint JSON atomically with updated timestamp."""
    ckpt["updated_at"] = time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())
    return atomic_write_json(ckpt_path, ckpt)


def verify_drive_op(
    ckpt: Dict[str, Any],
    op_name: str,
    drive_root: str | Path,
    verify_hash: bool = False,
) -> bool:
    """Return True if an operation is marked done and all checkpointed Drive artifacts validate."""
    op = ckpt.get("ops", {}).get(op_name)
    if not isinstance(op, dict) or op.get("status") != "done":
        return False

    artifacts = op.get("artifacts")
    if not artifacts:
        return True

    root = Path(drive_root)
    if isinstance(artifacts, dict):
        items: Iterable[tuple[str, Any]] = artifacts.items()
    else:
        return False

    for rel_path, meta in items:
        target = Path(rel_path)
        if not target.is_absolute():
            target = root / rel_path
        if not target.is_file():
            return False
        if isinstance(meta, dict):
            expected_size = meta.get("size_bytes")
            if expected_size is not None and target.stat().st_size != int(expected_size):
                return False
            expected_sha = meta.get("sha256")
            if verify_hash and expected_sha and sha256_file(target) != expected_sha:
                return False
    return True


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
    d_root = Path(drive_root)
    d_dir.mkdir(parents=True, exist_ok=True)

    dst_r1 = d_dir / f"{sample_id}_trimmed_R1.fastq.gz"
    dst_r2 = d_dir / f"{sample_id}_trimmed_R2.fastq.gz"

    info_r1 = atomic_copy_to_drive(trimmed_r1, dst_r1, compute_sha256=True)
    info_r2 = atomic_copy_to_drive(trimmed_r2, dst_r2, compute_sha256=True)

    rel_r1 = os.path.relpath(dst_r1, d_root).replace("\\", "/")
    rel_r2 = os.path.relpath(dst_r2, d_root).replace("\\", "/")

    artifacts = {
        rel_r1: {"size_bytes": info_r1["size_bytes"], "sha256": info_r1["sha256"]},
        rel_r2: {"size_bytes": info_r2["size_bytes"], "sha256": info_r2["sha256"]},
    }

    if ckpt is not None:
        fastp_op = ckpt.setdefault("ops", {}).setdefault("fastp", {"status": "done"})
        fastp_op.setdefault("artifacts", {}).update(artifacts)
        fastp_op["trimmed_fastq_drive_artifacts"] = artifacts
        if ckpt_path is not None:
            save_sample_checkpoint(ckpt_path, ckpt)

    return artifacts


def _verify_local_pair(
    local_r1: Path,
    local_r2: Path,
    meta_r1: Dict[str, Any],
    meta_r2: Dict[str, Any],
) -> bool:
    if not (local_r1.is_file() and local_r2.is_file()):
        return False
    if meta_r1.get("size_bytes") is not None and local_r1.stat().st_size != int(meta_r1["size_bytes"]):
        return False
    if meta_r2.get("size_bytes") is not None and local_r2.stat().st_size != int(meta_r2["size_bytes"]):
        return False
    return local_r1.stat().st_size > 0 and local_r2.stat().st_size > 0


def recover_trimmed_fastqs_from_drive(
    ckpt: Dict[str, Any],
    drive_root: str | Path,
    local_trimmed_r1: str | Path,
    local_trimmed_r2: str | Path,
    verify_hash: bool = True,
) -> bool:
    """Ensure local trimmed R1/R2 exist by recovering from validated Drive backup if needed."""
    local_r1 = Path(local_trimmed_r1)
    local_r2 = Path(local_trimmed_r2)

    fastp_op = ckpt.get("ops", {}).get("fastp", {})
    trimmed_artifacts = fastp_op.get("trimmed_fastq_drive_artifacts")
    if not isinstance(trimmed_artifacts, dict) or len(trimmed_artifacts) < 2:
        # Fallback: scan fastp artifacts for trimmed R1/R2 keys
        all_artifacts = fastp_op.get("artifacts", {})
        if isinstance(all_artifacts, dict):
            trimmed_artifacts = {
                k: v for k, v in all_artifacts.items() if "trimmed_R1" in k or "trimmed_R2" in k
            }
        else:
            trimmed_artifacts = {}

    if len(trimmed_artifacts) < 2:
        return False

    r1_entry = next(((k, v) for k, v in trimmed_artifacts.items() if "trimmed_R1" in k), None)
    r2_entry = next(((k, v) for k, v in trimmed_artifacts.items() if "trimmed_R2" in k), None)
    if r1_entry is None or r2_entry is None:
        return False

    rel_r1, meta_r1 = r1_entry
    rel_r2, meta_r2 = r2_entry

    if _verify_local_pair(local_r1, local_r2, meta_r1, meta_r2):
        return True

    d_root = Path(drive_root)
    drive_r1 = d_root / rel_r1
    drive_r2 = d_root / rel_r2
    if not (drive_r1.is_file() and drive_r2.is_file()):
        return False

    for d_path, meta in ((drive_r1, meta_r1), (drive_r2, meta_r2)):
        if meta.get("size_bytes") is not None and d_path.stat().st_size != int(meta["size_bytes"]):
            return False
        if verify_hash and meta.get("sha256") and sha256_file(d_path) != meta["sha256"]:
            return False

    atomic_copy_to_drive(drive_r1, local_r1, compute_sha256=False)
    atomic_copy_to_drive(drive_r2, local_r2, compute_sha256=False)
    return _verify_local_pair(local_r1, local_r2, meta_r1, meta_r2)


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
