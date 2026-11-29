"""Canonical storage and artifact manager for unified analysis runs.

Governs:
- Guaranteed unique, timestamped analysis Run IDs.
- Deterministic, non-overwriting directory structure: outputs/runs/<RUN_ID>/
- SHA-256 cryptographic verification for every generated output.
- Environment probing: Git commit SHA, Python, R, Bioconductor, DESeq2 versions.
- Centralized append-only run registry: outputs/runs/run_index.json
"""

from __future__ import annotations

from datetime import datetime, timezone
import hashlib
import json
import os
from pathlib import Path
import platform
import subprocess
import sys
from typing import Any

from src.pipeline.models import AnalysisRunManifest, StageExecutionRecord, StageStatus


def generate_run_id(dataset_id: str, timestamp: datetime | None = None) -> str:
    """Generate a guaranteed unique, chronological analysis run identifier.
    
    Format: RUN_{YYYYMMDD}_{HHMMSS}_{DATASET_ID}_{SHORT_HASH}
    Example: RUN_20261128_164500_GSE232218_a1b2c3d4
    """
    ts = timestamp or datetime.now(timezone.utc)
    ts_str = ts.strftime("%Y%m%d_%H%M%S")
    clean_ds = "".join(c for c in dataset_id if c.isalnum() or c in ("_", "-")).upper()
    entropy = f"{clean_ds}_{ts.isoformat()}_{os.getpid()}_{os.urandom(4).hex()}"
    short_hash = hashlib.sha256(entropy.encode("utf-8")).hexdigest()[:8]
    return f"RUN_{ts_str}_{clean_ds}_{short_hash}"


def sha256_file(path: str | Path, chunk_size: int = 1024 * 1024) -> str:
    """Compute the SHA-256 cryptographic checksum of a file on disk."""
    p = Path(path)
    if not p.is_file():
        raise FileNotFoundError(f"Cannot compute checksum: file not found at '{p}'")
    h = hashlib.sha256()
    with open(p, "rb") as f:
        while chunk := f.read(chunk_size):
            h.update(chunk)
    return h.hexdigest()


def probe_runtime_environment(r_binary_path: str = "Rscript") -> dict[str, str]:
    """Capture authoritative software versions and repository commit state."""
    env_info: dict[str, str] = {
        "python_version": sys.version.split()[0],
        "platform": platform.platform(),
        "git_commit_sha": "unknown",
        "r_version": "unknown",
        "bioconductor_version": "unknown",
        "deseq2_version": "unknown",
    }

    # Probe Git Commit SHA
    try:
        git_sha = subprocess.check_output(
            ["git", "rev-parse", "HEAD"],
            stderr=subprocess.DEVNULL,
            timeout=5,
        ).decode("utf-8").strip()
        env_info["git_commit_sha"] = git_sha
    except Exception:
        pass

    # Probe R / Bioconductor / DESeq2 versions
    try:
        r_cmd = (
            "cat(paste(R.version$major, R.version$minor, sep='.'), '\n'); "
            "if (requireNamespace('BiocManager', quietly=TRUE)) cat(as.character(BiocManager::version()), '\n') else cat('missing\n'); "
            "if (requireNamespace('DESeq2', quietly=TRUE)) cat(as.character(packageVersion('DESeq2')), '\n') else cat('missing\n');"
        )
        res = subprocess.run(
            [r_binary_path, "-e", r_cmd],
            capture_output=True,
            text=True,
            timeout=10,
        )
        if res.returncode == 0:
            lines = [ln.strip() for ln in res.stdout.strip().splitlines() if ln.strip()]
            if len(lines) >= 1:
                env_info["r_version"] = lines[0]
            if len(lines) >= 2:
                env_info["bioconductor_version"] = lines[1]
            if len(lines) >= 3:
                env_info["deseq2_version"] = lines[2]
    except Exception:
        pass

    return env_info


class CanonicalRunStore:
    """Manages isolated, non-overwriting storage of analysis run outputs."""

    def __init__(self, base_dir: str | Path = "outputs/runs") -> None:
        self.base_dir = Path(base_dir)
        self.base_dir.mkdir(parents=True, exist_ok=True)
        self.index_path = self.base_dir / "run_index.json"

    def initialize_run_directory(self, run_id: str) -> Path:
        """Create and return a pristine, dedicated output directory for the run."""
        run_dir = self.base_dir / run_id
        if run_dir.exists():
            raise FileExistsError(
                f"Run directory '{run_dir}' already exists. Silent overwriting is prohibited."
            )
        run_dir.mkdir(parents=True, exist_ok=False)
        return run_dir

    def save_manifest(
        self,
        run_dir: Path,
        manifest: AnalysisRunManifest,
    ) -> Path:
        """Serialize the analysis run manifest to JSON."""
        manifest_path = run_dir / "run_manifest.json"
        manifest_path.write_text(
            json.dumps(manifest.to_dict(), indent=2, sort_keys=True),
            encoding="utf-8",
        )
        return manifest_path

    def save_stage_status_summary(
        self,
        run_dir: Path,
        stages: tuple[StageExecutionRecord, ...],
    ) -> Path:
        """Serialize a high-level stage status summary JSON for quick dashboard querying."""
        summary = {
            s.stage_id: {
                "stage_name": s.stage_name,
                "status": str(s.status),
                "duration_seconds": s.duration_seconds,
                "output_files": list(s.output_files),
                "warnings": list(s.warnings),
                "errors": list(s.errors),
            }
            for s in stages
        }
        status_path = run_dir / "stage_status.json"
        status_path.write_text(
            json.dumps(summary, indent=2, sort_keys=True),
            encoding="utf-8",
        )
        return status_path

    def register_completed_run(
        self,
        manifest: AnalysisRunManifest,
    ) -> None:
        """Append or update the completed run in the central run index without modifying other runs."""
        index: dict[str, Any] = {"version": "1.0", "runs": {}}
        if self.index_path.is_file():
            try:
                index = json.loads(self.index_path.read_text(encoding="utf-8"))
            except Exception:
                index = {"version": "1.0", "runs": {}}

        if "runs" not in index:
            index["runs"] = {}

        index["runs"][manifest.run_id] = {
            "dataset_id": manifest.dataset_id,
            "route_name": manifest.route_name,
            "overall_status": str(manifest.overall_status),
            "start_time_utc": manifest.start_time_utc,
            "end_time_utc": manifest.end_time_utc,
            "canonical_output_dir": str(manifest.canonical_output_dir),
            "git_commit_sha": manifest.git_commit_sha,
            "artifact_count": len(manifest.artifacts),
        }

        # Write atomically
        tmp_index = self.base_dir / f"run_index_{os.getpid()}_{os.urandom(4).hex()}.tmp"
        tmp_index.write_text(
            json.dumps(index, indent=2, sort_keys=True),
            encoding="utf-8",
        )
        tmp_index.replace(self.index_path)

    def list_runs(self) -> list[dict[str, Any]]:
        """List all registered runs from index, or discover run directories with manifests."""
        runs_list = []
        if self.index_path.is_file():
            try:
                index = json.loads(self.index_path.read_text(encoding="utf-8"))
                for r_id, info in index.get("runs", {}).items():
                    info_copy = dict(info)
                    info_copy["run_id"] = r_id
                    runs_list.append(info_copy)
            except Exception:
                pass
        if not runs_list and self.base_dir.is_dir():
            # Fallback to directory scan
            for child in self.base_dir.iterdir():
                if child.is_dir() and (child / "run_manifest.json").exists():
                    m = self.load_manifest(child)
                    if m is not None:
                        runs_list.append({
                            "run_id": m.run_id,
                            "dataset_id": m.dataset_id,
                            "route_name": m.route_name,
                            "overall_status": str(m.overall_status),
                            "start_time_utc": m.start_time_utc,
                            "end_time_utc": m.end_time_utc,
                            "canonical_output_dir": str(child),
                            "git_commit_sha": m.git_commit_sha,
                            "artifact_count": len(m.artifacts),
                        })
        return sorted(runs_list, key=lambda x: x.get("start_time_utc", ""), reverse=True)

    def load_manifest(self, run_dir: Path | str) -> AnalysisRunManifest | None:
        """Load an AnalysisRunManifest from a run directory."""
        r_p = Path(run_dir)
        m_file = r_p / "run_manifest.json"
        if not m_file.exists():
            return None
        try:
            data = json.loads(m_file.read_text(encoding="utf-8"))
            return AnalysisRunManifest.from_dict(data)
        except Exception:
            return None

