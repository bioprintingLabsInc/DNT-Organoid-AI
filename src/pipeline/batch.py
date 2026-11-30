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

from src.pipeline.fingerprint import compute_analysis_fingerprint
from src.pipeline.models import AnalysisRunConfig, StageStatus, UnifiedPipelineResult
from src.pipeline.orchestrator import run_governed_pipeline
from src.pipeline.preflight import PreflightReport, PreflightStatus, run_dataset_preflight
from src.pipeline.storage import CanonicalRunStore
from src.storage.manifest import generate_run_checksum_manifest, verify_run_checksum_manifest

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
    allow_review_required: bool = False
    approved_datasets: tuple[str, ...] = ()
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
            current_fp = compute_analysis_fingerprint(config)
            existing_runs = store.list_runs()
            passed_runs = [
                r for r in existing_runs
                if r.get("dataset_id") == ds_id and r.get("overall_status") == "PASSED"
            ]

            reusable_run = None
            for candidate in reversed(passed_runs):
                cand_run_id = candidate.get("run_id")
                cand_dir_str = candidate.get("canonical_output_dir")
                if not cand_dir_str:
                    continue
                cand_dir = Path(cand_dir_str)
                if not cand_dir.exists():
                    logger.info(f"Candidate run '{cand_run_id}' dir '{cand_dir}' not found on disk. Cannot reuse.")
                    continue

                # Load candidate run manifest
                cand_manifest_path = cand_dir / "run_manifest.json"
                if not cand_manifest_path.exists():
                    logger.info(f"Candidate run '{cand_run_id}' missing run_manifest.json. Cannot reuse.")
                    continue

                try:
                    with open(cand_manifest_path, "r", encoding="utf-8") as mf:
                        cand_m = json.load(mf)
                except Exception as exc:
                    logger.warning(f"Could not read manifest for run '{cand_run_id}': {exc}")
                    continue

                # Check analysis fingerprint
                cand_params = cand_m.get("parameters", {})
                cand_fp = cand_params.get("analysis_fingerprint")
                if cand_fp:
                    if cand_fp != current_fp.fingerprint_hash:
                        logger.info(
                            f"Dataset '{ds_id}' candidate run '{cand_run_id}' fingerprint "
                            f"({cand_fp[:10]}...) does not match current configuration ({current_fp.fingerprint_hash[:10]}...). Cannot reuse."
                        )
                        continue
                else:
                    # Legacy fallback check: input hash + parameters
                    cand_assets = cand_m.get("input_assets", [])
                    cand_inp_hash = cand_assets[0].get("sha256") if cand_assets else None
                    if cand_inp_hash and cand_inp_hash != current_fp.input_file_sha256:
                        logger.info(f"Dataset '{ds_id}' candidate run '{cand_run_id}' input hash mismatch. Cannot reuse.")
                        continue
                    if (cand_params.get("design_formula") != config.design_formula or
                        cand_params.get("enable_stage8a") != config.enable_stage8a or
                        cand_params.get("enable_stage8b") != config.enable_stage8b or
                        cand_params.get("enable_stage8c") != config.enable_stage8c or
                        cand_params.get("enable_stage8d") != config.enable_stage8d):
                        logger.info(f"Dataset '{ds_id}' candidate run '{cand_run_id}' parameters mismatch. Cannot reuse.")
                        continue

                # Check artifact cryptographic integrity
                is_valid, errors = verify_run_checksum_manifest(cand_dir)
                if not is_valid:
                    logger.warning(
                        f"Dataset '{ds_id}' candidate run '{cand_run_id}' artifact integrity check failed "
                        f"({len(errors)} error(s)). Invalidating reuse: {errors[:3]}"
                    )
                    continue

                # Both fingerprint and artifact checksums verified 100%!
                reusable_run = candidate
                break

            if reusable_run:
                run_id = reusable_run.get("run_id")
                out_dir = reusable_run.get("canonical_output_dir")
                logger.info(
                    f"Dataset '{ds_id}' already has verified valid run '{run_id}' (PASSED, fingerprint verified, "
                    f"artifacts intact). Safely skipping execution to avoid duplication."
                )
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

                # CRITICAL INVARIANT: BLOCKED is NEVER bypassable, even if force_run=True!
                if preflight.overall_status == PreflightStatus.BLOCKED:
                    logger.warning(
                        f"Dataset '{ds_id}' preflight BLOCKED: {preflight.summary_message} "
                        f"(force_run={plan.force_run} cannot bypass mandatory scientific safeguards)."
                    )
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

                # Approval Policy: REVIEW_REQUIRED with approval-required findings requires explicit approval
                if preflight.overall_status == PreflightStatus.REVIEW_REQUIRED:
                    if preflight.has_approval_required_findings:
                        is_approved = plan.allow_review_required or (ds_id in plan.approved_datasets)
                        if not is_approved:
                            reasons = [f.check_name for f in preflight.approval_required_findings]
                            logger.warning(
                                f"Dataset '{ds_id}' preflight REVIEW_REQUIRED with scientific issues requiring explicit approval: "
                                f"{reasons}. Halting execution."
                            )
                            dataset_results[ds_id] = BatchDatasetResult(
                                dataset_id=ds_id,
                                status="HALTED_REVIEW_REQUIRED",
                                preflight_report=preflight_dict,
                                stage_statuses={k: str(v) for k, v in preflight.stage_eligibility.items()},
                                duration_seconds=time.perf_counter() - t0,
                                error_message=f"Preflight requires explicit approval for: {', '.join(reasons)}",
                            )
                            blocked_count += 1
                            continue
                        else:
                            logger.info(
                                f"Dataset '{ds_id}' has REVIEW_REQUIRED findings, but explicit approval was granted. Proceeding with execution."
                            )
                    else:
                        logger.info(
                            f"Dataset '{ds_id}' has {len(preflight.advisory_findings)} advisory warning(s); proceeding automatically."
                        )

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

            # Generate authoritative cryptographic checksum manifest for new run
            try:
                generate_run_checksum_manifest(result.canonical_output_dir)
            except Exception as exc:
                logger.warning(f"Could not generate checksum manifest for run '{result.run_id}': {exc}")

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
