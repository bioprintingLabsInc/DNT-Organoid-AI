"""Cryptographic storage manifest and verification manager for DNT-Organoid-AI scientific outputs.

Governs:
1. Generating authoritative SHA-256 checksum manifests ('checksums.sha256' and 'artifact_catalog.json').
2. Independent cryptographic verification of saved run outputs across machines.
3. Packaging runs into compressed archive bundles with embedded checksum manifests.
4. Unpacking and validating archives on destination environments without data loss.
5. Preserving lightweight manifests in GitHub while isolating multi-GB scientific matrices from git history.
"""

from __future__ import annotations

from dataclasses import asdict, dataclass
from datetime import datetime, timezone
import hashlib
import json
import logging
from pathlib import Path
import tarfile
from typing import Any

logger = logging.getLogger(__name__)


@dataclass(frozen=True, slots=True)
class ArtifactEntry:
    """Metadata and cryptographic checksum for an individual scientific output file."""

    filename: str
    relative_path: str
    sha256_checksum: str
    size_bytes: int
    modified_time_utc: str

    def to_dict(self) -> dict[str, Any]:
        return asdict(self)


@dataclass(frozen=True, slots=True)
class RunArtifactCatalog:
    """Consolidated cryptographic catalog of all artifacts for an analysis run."""

    run_id: str
    dataset_id: str
    git_commit_sha: str
    created_at_utc: str
    total_artifacts: int
    total_size_bytes: int
    artifacts: tuple[ArtifactEntry, ...]

    def to_dict(self) -> dict[str, Any]:
        return {
            "run_id": self.run_id,
            "dataset_id": self.dataset_id,
            "git_commit_sha": self.git_commit_sha,
            "created_at_utc": self.created_at_utc,
            "total_artifacts": self.total_artifacts,
            "total_size_bytes": self.total_size_bytes,
            "artifacts": [a.to_dict() for a in self.artifacts],
        }


def sha256_file(path: Path | str, chunk_size: int = 4 * 1024 * 1024) -> str:
    """Computes the SHA-256 cryptographic digest of a file in streaming chunks."""
    p = Path(path)
    hasher = hashlib.sha256()
    with open(p, "rb") as f:
        while chunk := f.read(chunk_size):
            hasher.update(chunk)
    return hasher.hexdigest()


def generate_run_checksum_manifest(
    run_dir: Path | str,
    output_manifest_name: str = "checksums.sha256",
    output_catalog_name: str = "artifact_catalog.json",
) -> tuple[Path, Path]:
    """Scans all output files in a run directory, generates checksums.sha256 and artifact_catalog.json."""
    r_dir = Path(run_dir).resolve()
    if not r_dir.is_dir():
        raise ValueError(f"Run directory '{r_dir}' does not exist or is not a directory.")

    # Read run_manifest.json if present
    run_id = r_dir.name
    dataset_id = "unknown"
    git_sha = "unknown"
    manifest_path = r_dir / "run_manifest.json"
    if manifest_path.exists():
        try:
            with open(manifest_path, "r", encoding="utf-8") as f:
                m_data = json.load(f)
                run_id = m_data.get("run_id", run_id)
                dataset_id = m_data.get("dataset_id", dataset_id)
                git_sha = m_data.get("git_commit_sha", git_sha)
        except Exception as exc:
            logger.warning(f"Could not parse run_manifest.json in '{r_dir}': {exc}")

    entries: list[ArtifactEntry] = []
    sha_lines: list[str] = []

    # Files to exclude from the checksum calculation itself
    excluded_names = {output_manifest_name, output_catalog_name, ".DS_Store", "Thumbs.db"}

    for item in sorted(r_dir.rglob("*")):
        if item.is_file() and item.name not in excluded_names:
            rel_path = item.relative_to(r_dir).as_posix()
            size = item.stat().st_size
            mtime = datetime.fromtimestamp(item.stat().st_mtime, tz=timezone.utc).isoformat()
            digest = sha256_file(item)

            entries.append(ArtifactEntry(
                filename=item.name,
                relative_path=rel_path,
                sha256_checksum=digest,
                size_bytes=size,
                modified_time_utc=mtime,
            ))
            # Standard sha256sum format: "<hash>  <relative_path>"
            sha_lines.append(f"{digest}  {rel_path}")

    # Write checksums.sha256
    manifest_out = r_dir / output_manifest_name
    with open(manifest_out, "w", encoding="utf-8") as f:
        f.write("\n".join(sha_lines) + "\n")

    # Write artifact_catalog.json
    catalog = RunArtifactCatalog(
        run_id=run_id,
        dataset_id=dataset_id,
        git_commit_sha=git_sha,
        created_at_utc=datetime.now(timezone.utc).isoformat(),
        total_artifacts=len(entries),
        total_size_bytes=sum(e.size_bytes for e in entries),
        artifacts=tuple(entries),
    )
    catalog_out = r_dir / output_catalog_name
    with open(catalog_out, "w", encoding="utf-8") as f:
        json.dump(catalog.to_dict(), f, indent=2)

    logger.info(f"Generated cryptographic checksum manifest ({len(entries)} artifacts) at '{manifest_out}'.")
    return manifest_out, catalog_out


def verify_run_checksum_manifest(
    run_dir: Path | str,
    manifest_name: str = "checksums.sha256",
) -> tuple[bool, list[str]]:
    """Verifies all files in a run directory against its checksums.sha256 manifest.
    
    Returns (is_valid, error_messages).
    """
    r_dir = Path(run_dir).resolve()
    manifest_file = r_dir / manifest_name
    if not manifest_file.exists():
        return False, [f"Manifest file '{manifest_file}' not found."]

    errors: list[str] = []
    verified_count = 0

    with open(manifest_file, "r", encoding="utf-8") as f:
        for line_num, line in enumerate(f, 1):
            line = line.strip()
            if not line or line.startswith("#"):
                continue

            parts = line.split(maxsplit=1)
            if len(parts) != 2:
                errors.append(f"Line {line_num}: Malformed manifest line: '{line}'")
                continue

            expected_hash, rel_path = parts[0], parts[1].lstrip("*").strip()
            target_file = r_dir / rel_path

            if not target_file.exists():
                errors.append(f"Missing file: '{rel_path}' does not exist in run directory.")
                continue

            actual_hash = sha256_file(target_file)
            if actual_hash.lower() != expected_hash.lower():
                errors.append(
                    f"Checksum mismatch for '{rel_path}': expected {expected_hash}, calculated {actual_hash}."
                )
            else:
                verified_count += 1

    is_valid = (len(errors) == 0)
    logger.info(f"Checksum verification for '{r_dir.name}': {verified_count} verified, {len(errors)} errors.")
    return is_valid, errors


def package_run_archive(
    run_dir: Path | str,
    archive_out_path: Path | str,
    compression: str = "gz",
) -> Path:
    """Packages an entire run directory into a tar archive with embedded checksum manifests."""
    r_dir = Path(run_dir).resolve()
    out_archive = Path(archive_out_path).resolve()
    out_archive.parent.mkdir(parents=True, exist_ok=True)

    # Ensure checksums exist before packaging
    generate_run_checksum_manifest(r_dir)

    mode = f"w:{compression}" if compression else "w"
    with tarfile.open(out_archive, mode) as tar:
        tar.add(r_dir, arcname=r_dir.name)

    logger.info(f"Packaged run '{r_dir.name}' into '{out_archive}' ({out_archive.stat().st_size:,} bytes).")
    return out_archive


def unpack_and_verify_archive(
    archive_path: Path | str,
    target_extract_dir: Path | str,
) -> tuple[bool, list[str]]:
    """Unpacks a tar archive and cryptographically verifies all files against embedded checksums."""
    arc_path = Path(archive_path).resolve()
    dest_dir = Path(target_extract_dir).resolve()
    dest_dir.mkdir(parents=True, exist_ok=True)

    if not arc_path.exists():
        return False, [f"Archive '{arc_path}' does not exist."]

    # Unpack
    with tarfile.open(arc_path, "r:*") as tar:
        # Get root dir name from tar
        root_names = {m.name.split("/")[0] for m in tar.getmembers() if m.name}
        tar.extractall(path=dest_dir)

    if len(root_names) == 1:
        extracted_run_dir = dest_dir / list(root_names)[0]
    else:
        extracted_run_dir = dest_dir

    # Verify extracted files
    return verify_run_checksum_manifest(extracted_run_dir)
