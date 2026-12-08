"""Declared/detected consistency checks and modality-aware route selection."""

from typing import Any

from src.ingestion import AssetResult, AssetStatus, Confidence, Route, inspect_asset, register_assets
from src.ingestion.models import AssetFinding, Detection, RegisteredAsset
from src.metadata import MetadataValidator, ValidationStatus

from .detector import detect_format


_ROUTING_EXECUTION_KEYS = {
    "processing_provenance",
    "enable_processed_execution",
    "enable_deg_execution",
    "enable_single_cell_execution",
    "provenance_overrides",
    "sheet_name",
    "output_tsv_path",
    "published_analysis_method",
    "published_test_statistic_type",
    "published_design_formula",
    "published_design_rationale",
}


def route_metadata_assets(metadata: dict[str, Any]) -> tuple[AssetResult, ...]:
    """Validate canonical metadata, inspect each local asset, and route safely."""
    validator = MetadataValidator()
    canonical_meta = {k: v for k, v in metadata.items() if k not in _ROUTING_EXECUTION_KEYS}
    if "input_data_assets" in canonical_meta and isinstance(canonical_meta["input_data_assets"], list):
        cleaned_assets = []
        for a in canonical_meta["input_data_assets"]:
            if isinstance(a, dict):
                cleaned_assets.append({k: v for k, v in a.items() if k not in _ROUTING_EXECUTION_KEYS})
            else:
                cleaned_assets.append(a)
        canonical_meta["input_data_assets"] = cleaned_assets

    metadata_result = validator.validate(canonical_meta)
    registrations = register_assets(metadata)
    return tuple(_route(asset, metadata_result.status == ValidationStatus.INVALID) for asset in registrations)


def _route(asset: RegisteredAsset, metadata_invalid: bool) -> AssetResult:
    inspection = inspect_asset(asset.local_path)
    detection = detect_format(asset, inspection)
    findings = list(detection.findings)
    if metadata_invalid:
        findings.append(AssetFinding("ERROR", "metadata_invalid", "metadata", "Canonical metadata is invalid; routing cannot be approved."))
    est_aliases = {"estimated_counts", "fractional_counts", "rsem_expected_counts", "salmon_numreads", "raw_counts"}
    compat_est = asset.declared_format in est_aliases and detection.detected_format == "estimated_counts"
    mismatch = bool(asset.declared_format and detection.detected_format and asset.declared_format != detection.detected_format and not compat_est)
    if mismatch:
        findings.append(AssetFinding("WARNING", "declared_detected_mismatch", "input_data_format", f"Declared format '{asset.declared_format}' conflicts with detected '{detection.detected_format}'."))
    route, route_findings = _select_route(asset, detection)
    if mismatch:
        route = Route.MANUAL_REVIEW
    findings.extend(route_findings)
    findings = tuple(sorted(findings, key=lambda item: (item.severity, item.rule, item.path, item.message)))
    status = AssetStatus.INVALID if any(item.severity == "ERROR" for item in findings) else AssetStatus.NEEDS_REVIEW if findings or route == Route.MANUAL_REVIEW else AssetStatus.READY
    return AssetResult(asset.asset_id, asset.source_reference, asset.declared_format, detection.detected_format, detection.confidence, detection.evidence, asset.modalities, route, status, findings)


def _select_route(asset: RegisteredAsset, detection: Detection) -> tuple[Route, tuple[AssetFinding, ...]]:
    detected = detection.detected_format
    modalities = set(asset.modalities)
    if asset.declared_format == "UMI_counts" and "bulk_rna_seq" in modalities:
        return _manual("Declared UMI_counts are incompatible with bulk_rna_seq routing", "umi_modality")
    if asset.declared_format == "raw_counts" and modalities and modalities != {"bulk_rna_seq"}:
        return _manual("Declared raw_counts cannot be routed as bulk counts for this modality", "raw_counts_modality")
    if detected in {"FASTQ", "SRA"}:
        return Route.RAW_READ_PIPELINE, ()
    if detected in {"raw_counts", "estimated_counts"}:
        if modalities == {"bulk_rna_seq"}:
            return Route.BULK_RAW_COUNT_PIPELINE, ()
        return _manual(f"{detected} require unambiguous bulk_rna_seq assay metadata", "raw_counts_modality")
    if detected == "UMI_counts":
        if modalities and modalities <= {"scRNA_seq", "snRNA_seq"}:
            return Route.SINGLE_CELL_COUNT_PIPELINE, ()
        return _manual("UMI_counts require compatible scRNA_seq or snRNA_seq metadata", "umi_modality")
    if detected == "H5AD":
        if modalities and modalities <= {"scRNA_seq", "snRNA_seq"}:
            return Route.SINGLE_CELL_OBJECT_PIPELINE, ()
        return _manual("H5AD requires compatible scRNA_seq or snRNA_seq metadata", "h5ad_modality")
    if detected == "processed_expression_matrix":
        return Route.PROCESSED_EXPRESSION_PIPELINE, ()
    if detected == "differential_expression_table":
        return Route.DIFFERENTIAL_EXPRESSION_PIPELINE, ()
    if detected == "RDS":
        return _manual("RDS object contents are not interpreted automatically", "rds_manual_review")
    return Route.MANUAL_REVIEW, ()


def _manual(message: str, rule: str) -> tuple[Route, tuple[AssetFinding, ...]]:
    return Route.MANUAL_REVIEW, (AssetFinding("WARNING", rule, "route", message),)
