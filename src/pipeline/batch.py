"""Governed batch execution and failure isolation engine for DNT-Organoid-AI.

Governs:
1. Multi-dataset batch scheduling and queue orchestration.
2. Complete failure isolation: an exception or invariant failure in Dataset A NEVER terminates or corrupts Dataset B.
3. Automated preflight gating: datasets with fatal metadata/count defects are halted before expensive computation.
4. Idempotency & non-overwrite: pre-existing valid production runs are preserved and safely reused by default.
5. Strict feature quarantine: blocked scientific stages (e.g. Stage 8B) cannot contaminate downstream evidence or AI-training datasets.
6. Centralized batch reporting and persistent execution history.
"""

from __future__ import annotations

from dataclasses import asdict, dataclass, field
from datetime import datetime, timezone
import json
import logging
from pathlib import Path
import time
from typing import Any

from src.pipeline.models import AnalysisRunConfig, StageStatus, UnifiedPipelineResult
from src.pipeline.orchestrator import run_governed_pipeline
from src.pipeline.preflight import PreflightReport, PreflightStatus, run_dataset_preflight
from src.pipeline.storage import CanonicalRunStore

logger = logging.getLogger(__name__)


@dataclass(frozen=True, slots=True)
class BatchDatasetResult:
    """Outcome and execution metrics for a single dataset within a batch."""

    dataset_id: str
    status: str  # "PASSED", "BLOCKED", "FAILED", "SKIPPED_ALREADY_PASSED"
    run_id: str | None = None
    canonical_output_dir: str | None = None
    preflight_report: dict[str, Any] | None = None
    stage_statuses: dict[str, str] = field(default_factory=dict)
    duration_seconds: float = 0.0
    error_message: str | None = None

    def to_dict(self) -> dict[str, Any]:
        return asdict(self)


@dataclass(frozen=True, slots=True)
class BatchRunReport:
    """Comprehensive report for an entire multi-dataset batch execution."""

    batch_id: str
    total_datasets: int
    passed_count: int
    blocked_count: int
    failed_count: int
    skipped_count: int
    dataset_results: dict[str, BatchDatasetResult]
    start_time_utc: str
    end_time_utc: str
    duration_seconds: float
    overall_success: bool

    def to_dict(self) -> dict[str, Any]:
        return {
            "batch_id": self.batch_id,
            "total_datasets": self.total_datasets,
            "passed_count": self.passed_count,
            "blocked_count": self.blocked_count,
            "failed_count": self.failed_count,
            "skipped_count": self.skipped_count,
            "dataset_results": {k: v.to_dict() for k, v in self.dataset_results.items()},
            "start_time_utc": self.start_time_utc,
            "end_time_utc": self.end_time_utc,
            "duration_seconds": self.duration_seconds,
            "overall_success": self.overall_success,
        }


@dataclass(frozen=True, slots=True)
class BatchExecutionPlan:
    """Governed plan for executing a batch of dataset analysis runs."""

    configs: tuple[AnalysisRunConfig, ...]
    continue_on_failure: bool = True
    skip_already_passed: bool = True
    run_preflight: bool = True
    force_run: bool = False
    mock_deseq2_runner: Any = None
    mock_gsea_runner: Any = None
    output_base_dir: Path = field(default_factory=lambda: Path("outputs/runs"))


def execute_governed_batch(plan: BatchExecutionPlan) -> BatchRunReport:
    """Executes a governed batch of dataset analyses with complete failure isolation and preflight gating."""
    batch_start = datetime.now(timezone.utc)
    batch_id = f"BATCH_{batch_start.strftime('%Y%m%d_%H%M%S')}"
    t_batch_start = time.perf_counter()

    logger.info(f"Starting governed batch execution '{batch_id}' with {len(plan.configs)} dataset(s).")
    store = CanonicalRunStore(base_dir=plan.output_base_dir)

    dataset_results: dict[str, BatchDatasetResult] = {}
    passed_count = 0
    blocked_count = 0
    failed_count = 0
    skipped_count = 0

    for i, config in enumerate(plan.configs, 1):
        ds_id = config.dataset_id
        t0 = time.perf_counter()
        logger.info(f"[{i}/{len(plan.configs)}] Processing dataset '{ds_id}'...")

        # 1. Idempotency Check: Skip if already passed and not forced
        if plan.skip_already_passed and not plan.force_run:
            existing_runs = store.list_runs()
            passed_runs = [
                r for r in existing_runs
                if r.get("dataset_id") == ds_id and r.get("overall_status") == "PASSED"
            ]
            if passed_runs:
                # Re-use most recent passed run
                latest_passed = passed_runs[-1]
                run_id = latest_passed.get("run_id")
                out_dir = latest_passed.get("canonical_output_dir")
                logger.info(f"Dataset '{ds_id}' already has verified valid run '{run_id}' (PASSED). Skipping execution to avoid duplication.")
                dataset_results[ds_id] = BatchDatasetResult(
                    dataset_id=ds_id,
                    status="SKIPPED_ALREADY_PASSED",
                    run_id=run_id,
                    canonical_output_dir=out_dir,
                    duration_seconds=time.perf_counter() - t0,
                )
                skipped_count += 1
                continue

        # 2. Preflight Gate
        preflight_dict = None
        if plan.run_preflight:
            try:
                preflight = run_dataset_preflight(
                    config=config,
                    check_r_packages=(plan.mock_deseq2_runner is None),
                )
                preflight_dict = preflight.to_dict()

                if preflight.overall_status == PreflightStatus.BLOCKED and not plan.force_run:
                    logger.warning(f"Dataset '{ds_id}' preflight BLOCKED: {preflight.summary_message}")
                    dataset_results[ds_id] = BatchDatasetResult(
                        dataset_id=ds_id,
                        status="BLOCKED",
                        preflight_report=preflight_dict,
                        stage_statuses={k: str(v) for k, v in preflight.stage_eligibility.items()},
                        duration_seconds=time.perf_counter() - t0,
                        error_message=f"Preflight blocked: {preflight.summary_message}",
                    )
                    blocked_count += 1
                    continue
            except Exception as exc:
                logger.error(f"Dataset '{ds_id}' preflight failed with exception: {exc}", exc_info=True)
                if not plan.continue_on_failure:
                    raise
                dataset_results[ds_id] = BatchDatasetResult(
                    dataset_id=ds_id,
                    status="FAILED",
                    duration_seconds=time.perf_counter() - t0,
                    error_message=f"Preflight exception: {exc}",
                )
                failed_count += 1
                continue

        # 3. Isolated Pipeline Execution
        try:
            result: UnifiedPipelineResult = run_governed_pipeline(
                config=config,
                mock_deseq2_runner=plan.mock_deseq2_runner,
                mock_gsea_runner=plan.mock_gsea_runner,
            )

            stage_statuses = {s.stage_id: str(s.status) for s in result.manifest.stages}
            dur = time.perf_counter() - t0

            if result.manifest.overall_status == StageStatus.PASSED:
                logger.info(f"Dataset '{ds_id}' completed successfully in {dur:.2f}s (Run ID: {result.run_id}).")
                dataset_results[ds_id] = BatchDatasetResult(
                    dataset_id=ds_id,
                    status="PASSED",
                    run_id=result.run_id,
                    canonical_output_dir=str(result.canonical_output_dir),
                    preflight_report=preflight_dict,
                    stage_statuses=stage_statuses,
                    duration_seconds=dur,
                )
                passed_count += 1
            elif result.manifest.overall_status == StageStatus.BLOCKED:
                logger.warning(f"Dataset '{ds_id}' halted as BLOCKED in {dur:.2f}s (Run ID: {result.run_id}).")
                dataset_results[ds_id] = BatchDatasetResult(
                    dataset_id=ds_id,
                    status="BLOCKED",
                    run_id=result.run_id,
                    canonical_output_dir=str(result.canonical_output_dir),
                    preflight_report=preflight_dict,
                    stage_statuses=stage_statuses,
                    duration_seconds=dur,
                    error_message=result.error_message,
                )
                blocked_count += 1
            else:
                logger.error(f"Dataset '{ds_id}' execution FAILED in {dur:.2f}s (Run ID: {result.run_id}).")
                dataset_results[ds_id] = BatchDatasetResult(
                    dataset_id=ds_id,
                    status="FAILED",
                    run_id=result.run_id,
                    canonical_output_dir=str(result.canonical_output_dir),
                    preflight_report=preflight_dict,
                    stage_statuses=stage_statuses,
                    duration_seconds=dur,
                    error_message=result.error_message or "Pipeline execution failed.",
                )
                failed_count += 1

        except Exception as exc:
            logger.error(f"Unhandled exception during pipeline execution for dataset '{ds_id}': {exc}", exc_info=True)
            dur = time.perf_counter() - t0
            dataset_results[ds_id] = BatchDatasetResult(
                dataset_id=ds_id,
                status="FAILED",
                preflight_report=preflight_dict,
                duration_seconds=dur,
                error_message=f"Unhandled exception: {exc}",
            )
            failed_count += 1

            if not plan.continue_on_failure:
                logger.error(f"Batch execution terminating early due to failure in dataset '{ds_id}'.")
                break

    batch_end = datetime.now(timezone.utc)
    total_dur = time.perf_counter() - t_batch_start
    overall_success = (failed_count == 0)

    report = BatchRunReport(
        batch_id=batch_id,
        total_datasets=len(plan.configs),
        passed_count=passed_count,
        blocked_count=blocked_count,
        failed_count=failed_count,
        skipped_count=skipped_count,
        dataset_results=dataset_results,
        start_time_utc=batch_start.isoformat(),
        end_time_utc=batch_end.isoformat(),
        duration_seconds=total_dur,
        overall_success=overall_success,
    )

    # Save batch summary to output directory
    batch_summary_path = plan.output_base_dir / f"{batch_id}_summary.json"
    try:
        plan.output_base_dir.mkdir(parents=True, exist_ok=True)
        with open(batch_summary_path, "w", encoding="utf-8") as f:
            json.dump(report.to_dict(), f, indent=2)
        logger.info(f"Saved batch summary to '{batch_summary_path}'.")
    except Exception as exc:
        logger.warning(f"Could not persist batch summary file: {exc}")

    return report
