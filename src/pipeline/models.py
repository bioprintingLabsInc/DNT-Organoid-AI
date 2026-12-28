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

    @classmethod
    def from_dict(cls, data: dict[str, Any]) -> "StageExecutionRecord":
        status_val = data.get("status", "NOT_RUN")
        if isinstance(status_val, str):
            status = StageStatus(status_val) if status_val in [s.value for s in StageStatus] else StageStatus.FAILED
        else:
            status = status_val
        return cls(
            stage_id=data["stage_id"],
            stage_name=data["stage_name"],
            status=status,
            start_time_utc=data.get("start_time_utc", ""),
            end_time_utc=data.get("end_time_utc", ""),
            duration_seconds=float(data.get("duration_seconds", 0.0)),
            output_files=tuple(data.get("output_files", ())),
            metrics=dict(data.get("metrics", {})),
            warnings=tuple(data.get("warnings", ())),
            errors=tuple(data.get("errors", ())),
        )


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

    @classmethod
    def from_dict(cls, data: dict[str, Any]) -> "AnalysisRunManifest":
        status_val = data.get("overall_status", "FAILED")
        if isinstance(status_val, str):
            overall_status = StageStatus(status_val) if status_val in [s.value for s in StageStatus] else StageStatus.FAILED
        else:
            overall_status = status_val
        raw_stages = data.get("stages", [])
        stages = tuple(
            s if isinstance(s, StageExecutionRecord) else StageExecutionRecord.from_dict(s)
            for s in raw_stages
        )
        return cls(
            run_id=data["run_id"],
            dataset_id=data["dataset_id"],
            route_name=data["route_name"],
            start_time_utc=data.get("start_time_utc", ""),
            end_time_utc=data.get("end_time_utc", ""),
            overall_status=overall_status,
            git_commit_sha=data.get("git_commit_sha", "unknown"),
            software_versions=dict(data.get("software_versions", {})),
            parameters=dict(data.get("parameters", {})),
            input_assets=tuple(data.get("input_assets", ())),
            stages=stages,
            artifacts=dict(data.get("artifacts", {})),
            canonical_output_dir=data.get("canonical_output_dir", ""),
        )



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
    enable_aop_integration: bool = False
    r_binary_path: str = "Rscript"
    timeout_seconds: int = 600
    collision_disposition: dict[str, Any] | None = None
    enable_processed_execution: bool = False
    enable_deg_execution: bool = False
    enable_single_cell_execution: bool = False
    enable_raw_read_execution: bool = False
    retain_per_contrast_stage8d_csvs: bool = True
    resume_stage8c_from_dir: Path | None = None
    expected_gsea_software_versions: dict[str, str] | None = None
    expected_gsea_parameters: dict[str, Any] | None = None
    training_chemical_ids: tuple[str, ...] | None = None
    held_out_chemical_ids: tuple[str, ...] | None = None
    training_study_family_ids: tuple[str, ...] | None = None
    held_out_study_family_ids: tuple[str, ...] | None = None
    frozen_coresponse_network: Any = None

    def to_dict(self) -> dict[str, Any]:
        d = {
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
        if self.collision_disposition is not None:
            d["collision_disposition"] = self.collision_disposition
        if self.enable_processed_execution:
            d["enable_processed_execution"] = True
        if self.enable_deg_execution:
            d["enable_deg_execution"] = True
        if self.enable_single_cell_execution:
            d["enable_single_cell_execution"] = True
        if self.enable_raw_read_execution:
            d["enable_raw_read_execution"] = True
        if self.enable_aop_integration:
            d["enable_aop_integration"] = True
        if not self.retain_per_contrast_stage8d_csvs:
            d["retain_per_contrast_stage8d_csvs"] = False
        if self.resume_stage8c_from_dir is not None:
            d["resume_stage8c_from_dir"] = str(self.resume_stage8c_from_dir)
        if self.training_chemical_ids is not None:
            d["training_chemical_ids"] = list(self.training_chemical_ids)
        if self.held_out_chemical_ids is not None:
            d["held_out_chemical_ids"] = list(self.held_out_chemical_ids)
        return d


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
