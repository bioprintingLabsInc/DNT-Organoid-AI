"""Data models and schemas for unified pipeline orchestration, stage tracking, and provenance.

Governs:
- Standardized stage execution statuses (PASSED, FAILED, BLOCKED, SKIPPED, NOT_APPLICABLE).
- Persistent analysis run identifiers linking all stage artifacts without replacing GSM or GSE IDs.
- Immutable run manifests recording git commit SHA, software runtime, parameters, input/output checksums.
"""

from __future__ import annotations

from dataclasses import asdict, dataclass, field
from enum import StrEnum
from pathlib import Path
from typing import Any


class StageStatus(StrEnum):
    """Governed evaluation status for an individual analysis stage."""

    PASSED = "PASSED"
    FAILED = "FAILED"
    BLOCKED = "BLOCKED"
    SKIPPED = "SKIPPED"
    NOT_APPLICABLE = "NOT_APPLICABLE"


@dataclass(frozen=True, slots=True)
class StageExecutionRecord:
    """Execution outcome, metrics, and artifact references for a single pipeline stage."""

    stage_id: str
    stage_name: str
    status: StageStatus
    start_time_utc: str
    end_time_utc: str
    duration_seconds: float
    output_files: tuple[str, ...] = ()
    metrics: dict[str, Any] = field(default_factory=dict)
    warnings: tuple[str, ...] = ()
    errors: tuple[str, ...] = ()

    def to_dict(self) -> dict[str, Any]:
        d = asdict(self)
        d["status"] = str(self.status)
        return d


@dataclass(frozen=True, slots=True)
class AnalysisRunManifest:
    """Comprehensive, tamper-evident manifest for an individual pipeline execution run."""

    run_id: str
    dataset_id: str
    route_name: str
    start_time_utc: str
    end_time_utc: str
    overall_status: StageStatus
    git_commit_sha: str
    software_versions: dict[str, str]
    parameters: dict[str, Any]
    input_assets: tuple[dict[str, Any], ...]
    stages: tuple[StageExecutionRecord, ...]
    artifacts: dict[str, str]  # relative_path -> sha256_checksum
    canonical_output_dir: str

    def to_dict(self) -> dict[str, Any]:
        d = asdict(self)
        d["overall_status"] = str(self.overall_status)
        d["stages"] = [s.to_dict() for s in self.stages]
        return d


@dataclass(frozen=True, slots=True)
class AnalysisRunConfig:
    """Input configuration driving a governed pipeline execution run."""

    dataset_id: str
    input_path: Path
    canonical_metadata: dict[str, Any]
    output_base_dir: Path = field(default_factory=lambda: Path("outputs/runs"))
    run_id: str | None = None
    force_route: str | None = None
    design_formula: str = "~ condition"
    enable_stage8a: bool = True
    enable_stage8b: bool = True
    enable_stage8c: bool = True
    enable_stage8d: bool = True
    r_binary_path: str = "Rscript"
    timeout_seconds: int = 600

    def to_dict(self) -> dict[str, Any]:
        return {
            "dataset_id": self.dataset_id,
            "input_path": str(self.input_path),
            "output_base_dir": str(self.output_base_dir),
            "run_id": self.run_id,
            "force_route": self.force_route,
            "design_formula": self.design_formula,
            "enable_stage8a": self.enable_stage8a,
            "enable_stage8b": self.enable_stage8b,
            "enable_stage8c": self.enable_stage8c,
            "enable_stage8d": self.enable_stage8d,
        }


@dataclass(frozen=True, slots=True)
class UnifiedPipelineResult:
    """Complete in-memory results and persisted references for a pipeline execution."""

    run_id: str
    dataset_id: str
    manifest: AnalysisRunManifest
    canonical_output_dir: Path
    stage_records: dict[str, StageExecutionRecord]
    artifacts: dict[str, Path]
    contrast_results: tuple[Any, ...] = ()
    registry: Any = None  # ConditionGeneResponseRegistry
    gsea_dataset: Any = None  # PathwayEnrichmentDataset
    network_summary: Any = None  # CoresponseEvaluationSummary / BiologicalNetwork
    evidence_dataset: Any = None  # ChemicalGenePathwayEvidenceDataset
    error_message: str | None = None

    @property
    def is_success(self) -> bool:
        return self.manifest.overall_status in (StageStatus.PASSED, StageStatus.BLOCKED)
