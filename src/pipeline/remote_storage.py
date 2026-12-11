"""Persistent Google Drive storage manager with local temporary compute caching.

Supports:
- Storing active, historical, and superseded scientific artifacts on Google Drive
  (default: G:\\My Drive\\DNT_Organoid_AI or DNT_GDRIVE_ROOT env var).
- Lossless .gz compression for large text/CSV/TSV files with dual SHA-256 tracking
  (source_sha256 for uncompressed content, remote_sha256 for stored file).
- Staging remote artifacts into local temporary storage for active computations
  and downstream AI/ML training without keeping duplicate copies in the repo.
"""

from __future__ import annotations

from dataclasses import dataclass
import gzip
import hashlib
import json
import os
from pathlib import Path
import shutil
import tempfile
from typing import Any

import pandas as pd


DEFAULT_GDRIVE_ROOT = Path(r"G:\My Drive\DNT_Organoid_AI")
COMPRESSIBLE_SUFFIXES = {".csv", ".tsv", ".txt"}
MIN_COMPRESS_BYTES = 64 * 1024  # 64 KB


def compute_sha256(path: str | Path, chunk_size: int = 512 * 1024) -> str:
    """Compute SHA-256 hex digest of a file using streaming reads with DriveFS retry."""
    import time
    p = Path(path)
    last_err: Exception | None = None
    for attempt in range(3):
        try:
            h = hashlib.sha256()
            with p.open("rb") as f:
                while chunk := f.read(chunk_size):
                    h.update(chunk)
            return h.hexdigest()
        except OSError as err:
            last_err = err
            if attempt < 2:
                time.sleep(1.0 * (attempt + 1))
    raise last_err  # type: ignore[misc]


def compute_gunzip_sha256(gz_path: str | Path, chunk_size: int = 512 * 1024) -> str:
    """Compute SHA-256 hex digest of the uncompressed stream inside a .gz file."""
    import time
    p = Path(gz_path)
    last_err: Exception | None = None
    for attempt in range(3):
        try:
            h = hashlib.sha256()
            with gzip.open(p, "rb") as f:
                while chunk := f.read(chunk_size):
                    h.update(chunk)
            return h.hexdigest()
        except OSError as err:
            last_err = err
            if attempt < 2:
                time.sleep(1.0 * (attempt + 1))
    raise last_err  # type: ignore[misc]


@dataclass(frozen=True)
class RemoteArtifactRecord:
    """Verified record of a file stored in Google Drive persistent storage."""

    tier: str
    dataset_id: str
    stage_folder: str
    local_source_path: str
    remote_path: str
    compression: str
    source_bytes: int
    remote_bytes: int
    source_sha256: str
    remote_sha256: str


class GoogleDriveStorageManager:
    """Manages persistent Google Drive storage and local temporary compute staging."""

    def __init__(
        self,
        gdrive_root: str | Path | None = None,
        local_temp_root: str | Path | None = None,
    ) -> None:
        env_root = os.environ.get("DNT_GDRIVE_ROOT")
        self.gdrive_root = Path(gdrive_root or env_root or DEFAULT_GDRIVE_ROOT)
        env_tmp = os.environ.get("DNT_LOCAL_TEMP_ROOT")
        self.local_temp_root = Path(
            local_temp_root or env_tmp or (Path(tempfile.gettempdir()) / "dnt_organoid_ai_cache")
        )

    def is_available(self) -> bool:
        """Return True if the configured Google Drive root or its parent mount is accessible."""
        return self.gdrive_root.exists() or self.gdrive_root.parent.exists()

    def ensure_structure(self) -> None:
        """Create top-level active, historical, superseded, references, metadata, and manifests dirs."""
        for sub in ("active", "historical", "superseded", "references", "metadata", "manifests"):
            (self.gdrive_root / sub).mkdir(parents=True, exist_ok=True)

    def stage_to_local_temp(
        self,
        remote_path: str | Path,
        expected_source_sha256: str | None = None,
        expected_remote_sha256: str | None = None,
        decompress_gz: bool = True,
    ) -> Path:
        """Copy (and optionally decompress) a remote file into local temporary storage.

        Verifies remote_sha256 and/or source_sha256 when provided.
        """
        r_path = Path(remote_path)
        if not r_path.is_absolute():
            r_path = self.gdrive_root / r_path
        if not r_path.exists():
            raise FileNotFoundError(f"Remote artifact not found: {r_path}")

        if expected_remote_sha256:
            actual_r_sha = compute_sha256(r_path)
            if actual_r_sha != expected_remote_sha256:
                raise ValueError(
                    f"Remote SHA-256 mismatch for {r_path}: expected {expected_remote_sha256}, got {actual_r_sha}"
                )

        self.local_temp_root.mkdir(parents=True, exist_ok=True)
        try:
            rel = r_path.relative_to(self.gdrive_root)
        except ValueError:
            rel = Path(r_path.name)

        if decompress_gz and r_path.suffix.lower() == ".gz":
            target = self.local_temp_root / rel.with_suffix("")
            target.parent.mkdir(parents=True, exist_ok=True)
            tmp_target = target.with_suffix(target.suffix + ".tmp")
            with gzip.open(r_path, "rb") as src, tmp_target.open("wb") as dst:
                shutil.copyfileobj(src, dst, length=4 * 1024 * 1024)
            tmp_target.replace(target)
        else:
            target = self.local_temp_root / rel
            target.parent.mkdir(parents=True, exist_ok=True)
            tmp_target = target.with_suffix(target.suffix + ".tmp")
            shutil.copy2(r_path, tmp_target)
            tmp_target.replace(target)

        if expected_source_sha256:
            actual_s_sha = compute_sha256(target)
            if actual_s_sha != expected_source_sha256:
                target.unlink(missing_ok=True)
                raise ValueError(
                    f"Source SHA-256 mismatch after staging {r_path}: expected {expected_source_sha256}, got {actual_s_sha}"
                )
        return target

    def read_dataframe(
        self,
        path_or_relative: str | Path,
        expected_source_sha256: str | None = None,
        **read_csv_kwargs: Any,
    ) -> pd.DataFrame:
        """Load a CSV/TSV (compressed or uncompressed) from Google Drive via local temp cache."""
        p = Path(path_or_relative)
        if not p.is_absolute() and not p.exists():
            p = self.gdrive_root / p
        local_p = self.stage_to_local_temp(p, expected_source_sha256=expected_source_sha256, decompress_gz=True)
        sep = "\t" if local_p.suffix.lower() == ".tsv" else read_csv_kwargs.pop("sep", ",")
        return pd.read_csv(local_p, sep=sep, **read_csv_kwargs)

    def copy_with_lossless_compression(
        self,
        local_file: Path,
        remote_dir: Path,
        tier: str,
        dataset_id: str,
        stage_folder: str,
        existing_index: dict[str, dict[str, Any]] | None = None,
    ) -> RemoteArtifactRecord:
        """Copy local_file into remote_dir, applying lossless gzip for large CSV/TSV/TXT."""
        remote_dir.mkdir(parents=True, exist_ok=True)
        src_size = local_file.stat().st_size
        should_compress = (
            local_file.suffix.lower() in COMPRESSIBLE_SUFFIXES and src_size >= MIN_COMPRESS_BYTES
        )
        dest_name = f"{local_file.name}.gz" if should_compress else local_file.name
        dest_path = remote_dir / dest_name
        rel_key = str(dest_path.relative_to(self.gdrive_root)).replace("\\", "/")

        # Resume check: skip re-copy if remote exists with matching size and manifest record
        if existing_index and rel_key in existing_index and dest_path.exists():
            prev = existing_index[rel_key]
            if (
                int(prev.get("source_bytes", -1)) == src_size
                and int(prev.get("remote_bytes", -1)) == dest_path.stat().st_size
                and prev.get("remote_sha256")
                and prev.get("source_sha256")
            ):
                return RemoteArtifactRecord(
                    tier=tier,
                    dataset_id=dataset_id,
                    stage_folder=stage_folder,
                    local_source_path=str(local_file).replace("\\", "/"),
                    remote_path=str(dest_path).replace("\\", "/"),
                    compression=str(prev["compression"]),
                    source_bytes=int(prev["source_bytes"]),
                    remote_bytes=int(prev["remote_bytes"]),
                    source_sha256=str(prev["source_sha256"]),
                    remote_sha256=str(prev["remote_sha256"]),
                )

        src_sha = compute_sha256(local_file)
        if should_compress:
            tmp_dest = dest_path.with_suffix(dest_path.suffix + ".tmp")
            with local_file.open("rb") as src, gzip.open(tmp_dest, "wb", compresslevel=6) as dst:
                shutil.copyfileobj(src, dst, length=4 * 1024 * 1024)
            tmp_dest.replace(dest_path)
            # Verify lossless round-trip SHA-256 from remote .gz
            gunzip_sha = compute_gunzip_sha256(dest_path)
            if gunzip_sha != src_sha:
                raise ValueError(f"Lossless gzip verification failed for {dest_path}: {gunzip_sha} != {src_sha}")
            rem_sha = compute_sha256(dest_path)
            compression = "gzip"
        else:
            tmp_dest = dest_path.with_suffix(dest_path.suffix + ".tmp")
            shutil.copy2(local_file, tmp_dest)
            tmp_dest.replace(dest_path)
            rem_sha = compute_sha256(dest_path)
            if rem_sha != src_sha:
                raise ValueError(f"Copy SHA-256 verification failed for {dest_path}: {rem_sha} != {src_sha}")
            compression = "none"

        return RemoteArtifactRecord(
            tier=tier,
            dataset_id=dataset_id,
            stage_folder=stage_folder,
            local_source_path=str(local_file).replace("\\", "/"),
            remote_path=str(dest_path).replace("\\", "/"),
            compression=compression,
            source_bytes=src_size,
            remote_bytes=dest_path.stat().st_size,
            source_sha256=src_sha,
            remote_sha256=rem_sha,
        )
