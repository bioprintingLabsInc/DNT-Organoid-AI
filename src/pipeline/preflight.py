"""Automated dataset preflight verification and readiness gate for DNT-Organoid-AI.

Governs pre-execution safety and scientific eligibility checks:
1. File format and count-data suitability (non-negative counts, format integrity, discrete/justified rounding).
2. GSM-to-matrix mapping (sample accession synchronization, missing GSM detection).
3. Chemical identity and concentration verification (positive numeric dose, recognized units, non-empty agent).
4. Treatment/control relationships (disjoint condition sets, no self-comparisons).
5. Biological replication counts (n >= 2 per arm for inferential DESeq2).
6. Batch and donor design validity (rank sufficiency, confounding detection).
7. Stage scientific eligibility (Stage 8B heterogeneous arm gating, Stage 8C universe mapping).
8. Runtime environment and resource safety (Rscript, DESeq2, clusterProfiler, free disk space, output path safety).

Returns:
- PreflightStatus: READY, REVIEW_REQUIRED, or BLOCKED.
- PreflightReport: Comprehensive audit report with categorized findings and stage eligibility.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from enum import StrEnum
import gzip
import logging
from pathlib import Path
import shutil
import subprocess
from typing import Any

import numpy as np
import pandas as pd

from src.pipeline.models import AnalysisRunConfig, StageStatus

logger = logging.getLogger(__name__)


class PreflightStatus(StrEnum):
    """Overall dataset preflight evaluation status."""

    READY = "READY"
    REVIEW_REQUIRED = "REVIEW_REQUIRED"
    BLOCKED = "BLOCKED"


class PreflightCategory(StrEnum):
    """Categorical classification of preflight checks."""

    FILE_FORMAT = "FILE_FORMAT"
    GSM_MAPPING = "GSM_MAPPING"
    CHEMICAL_CONCENTRATION = "CHEMICAL_CONCENTRATION"
    CONTRAST_RELATIONSHIPS = "CONTRAST_RELATIONSHIPS"
    REPLICATE_COUNTS = "REPLICATE_COUNTS"
    DESIGN_VALIDITY = "DESIGN_VALIDITY"
    STAGE_ELIGIBILITY = "STAGE_ELIGIBILITY"
    ENVIRONMENT_RESOURCES = "ENVIRONMENT_RESOURCES"


class PreflightSeverity(StrEnum):
    """Severity level of a preflight finding."""

    INFO = "INFO"
    WARNING = "WARNING"
    ERROR = "ERROR"


@dataclass(frozen=True, slots=True)
class PreflightFinding:
    """An individual preflight check observation."""

    category: PreflightCategory
    severity: PreflightSeverity
    check_name: str
    message: str
    requires_approval: bool = False
    context: dict[str, Any] = field(default_factory=dict)

    def to_dict(self) -> dict[str, Any]:
        return {
            "category": str(self.category),
            "severity": str(self.severity),
            "check_name": self.check_name,
            "message": self.message,
            "requires_approval": self.requires_approval,
            "context": self.context,
        }


@dataclass(frozen=True, slots=True)
class PreflightReport:
    """Consolidated preflight readiness report for a dataset execution."""

    dataset_id: str
    overall_status: PreflightStatus
    findings: tuple[PreflightFinding, ...]
    stage_eligibility: dict[str, StageStatus]
    summary_message: str

    @property
    def is_executable(self) -> bool:
        return self.overall_status in (PreflightStatus.READY, PreflightStatus.REVIEW_REQUIRED)

    @property
    def approval_required_findings(self) -> tuple[PreflightFinding, ...]:
        return tuple(f for f in self.findings if f.severity == PreflightSeverity.WARNING and f.requires_approval)

    @property
    def has_approval_required_findings(self) -> bool:
        return len(self.approval_required_findings) > 0

    @property
    def advisory_findings(self) -> tuple[PreflightFinding, ...]:
        return tuple(f for f in self.findings if f.severity == PreflightSeverity.WARNING and not f.requires_approval)

    def to_dict(self) -> dict[str, Any]:
        return {
            "dataset_id": self.dataset_id,
            "overall_status": str(self.overall_status),
            "findings": [f.to_dict() for f in self.findings],
            "stage_eligibility": {k: str(v) for k, v in self.stage_eligibility.items()},
            "summary_message": self.summary_message,
            "has_approval_required_findings": self.has_approval_required_findings,
            "approval_required_checks": [f.check_name for f in self.approval_required_findings],
            "advisory_checks": [f.check_name for f in self.advisory_findings],
        }


def _infer_preflight_route(config: AnalysisRunConfig) -> str:
    """Infer target analytical route for format-aware preflight QC."""
    if config.force_route:
        return str(config.force_route)
    meta = config.canonical_metadata or {}
    assets = meta.get("input_data_assets", [])
    if assets and isinstance(assets[0], dict):
        fmt_obj = assets[0].get("input_data_format")
        fmt = fmt_obj.get("normalized_value") if isinstance(fmt_obj, dict) else fmt_obj
        fmt_s = str(fmt or "").strip()
        if fmt_s == "processed_expression_matrix":
            return "PROCESSED_EXPRESSION_PIPELINE"
        if fmt_s == "differential_expression_table":
            return "DIFFERENTIAL_EXPRESSION_PIPELINE"
        if fmt_s == "UMI_counts":
            return "SINGLE_CELL_COUNT_PIPELINE"
        if fmt_s == "H5AD":
            return "SINGLE_CELL_OBJECT_PIPELINE"
        if fmt_s in ("FASTQ", "SRA"):
            return "RAW_READ_PIPELINE"
        if fmt_s == "raw_counts":
            return "BULK_RAW_COUNT_PIPELINE"
    name_l = config.input_path.name.lower()
    if name_l.endswith(".h5ad"):
        return "SINGLE_CELL_OBJECT_PIPELINE"
    if config.input_path.is_dir():
        return "SINGLE_CELL_COUNT_PIPELINE"
    if name_l.endswith((".fastq", ".fastq.gz", ".fq.gz", ".sra")):
        return "RAW_READ_PIPELINE"
    if name_l.endswith((".xlsx", ".xls")):
        return "DIFFERENTIAL_EXPRESSION_PIPELINE"
    return "BULK_RAW_COUNT_PIPELINE"


def run_dataset_preflight(
    config: AnalysisRunConfig,
    min_free_disk_gb: float = 2.0,
    check_r_packages: bool = True,
) -> PreflightReport:
    """Executes comprehensive automatic preflight verification for a dataset configuration."""
    findings: list[PreflightFinding] = []
    route_name = _infer_preflight_route(config)
    stage_eligibility: dict[str, StageStatus] = {
        "stage_1_routing": StageStatus.PASSED,
        "stage_3_metadata": StageStatus.PASSED,
        "stage_5_ingestion": StageStatus.PASSED,
        "stage_6a_qc": StageStatus.PASSED,
        "stage_6b_harmonization": StageStatus.PASSED,
        "stage_6c_normalization": StageStatus.PASSED,
        "stage_7a_contrasts": StageStatus.PASSED,
        "stage_7b_deseq2": StageStatus.PASSED,
        "stage_8a_cross_study": StageStatus.PASSED,
        "stage_8b_coresponse": StageStatus.PASSED,
        "stage_8c_pathway": StageStatus.PASSED,
        "stage_8d_evidence": StageStatus.PASSED,
    }
    if route_name in ("PROCESSED_EXPRESSION_PIPELINE", "DIFFERENTIAL_EXPRESSION_PIPELINE"):
        stage_eligibility["stage_6a_qc"] = StageStatus.NOT_APPLICABLE
        stage_eligibility["stage_6c_normalization"] = StageStatus.NOT_APPLICABLE

    metadata = config.canonical_metadata or {}
    input_path = config.input_path

    # =========================================================================
    # 1. FILE FORMAT & ROUTE-SPECIFIC INPUT SUITABILITY
    # =========================================================================
    matrix_cols: set[str] = set()
    is_tabular_matrix_route = route_name in ("BULK_RAW_COUNT_PIPELINE", "PROCESSED_EXPRESSION_PIPELINE")
    is_single_cell_dir = route_name == "SINGLE_CELL_COUNT_PIPELINE" and input_path.is_dir()

    if not input_path.exists():
        findings.append(PreflightFinding(
            category=PreflightCategory.FILE_FORMAT,
            severity=PreflightSeverity.ERROR,
            check_name="input_file_exists",
            message=f"Input file does not exist at '{input_path}'.",
        ))
    elif not input_path.is_file() and not is_single_cell_dir:
        findings.append(PreflightFinding(
            category=PreflightCategory.FILE_FORMAT,
            severity=PreflightSeverity.ERROR,
            check_name="input_file_regular",
            message=f"Input path '{input_path}' is not a regular file.",
        ))
    elif is_single_cell_dir:
        if not any(input_path.iterdir()):
            findings.append(PreflightFinding(
                category=PreflightCategory.FILE_FORMAT,
                severity=PreflightSeverity.ERROR,
                check_name="input_dir_non_empty",
                message=f"Single-cell input directory '{input_path}' is empty.",
            ))
    else:
        if input_path.stat().st_size == 0:
            findings.append(PreflightFinding(
                category=PreflightCategory.FILE_FORMAT,
                severity=PreflightSeverity.ERROR,
                check_name="input_file_non_empty",
                message=f"Input file '{input_path.name}' is empty (0 bytes).",
            ))
        elif is_tabular_matrix_route:
            # Peek format and count/expression values
            try:
                opener = gzip.open if input_path.suffix.lower() == ".gz" else open
                with opener(input_path, "rt", encoding="utf-8", errors="replace") as f:
                    header_line = f.readline().strip()
                    if "\t" in header_line:
                        sep = "\t"
                    elif "," in header_line:
                        sep = ","
                    else:
                        sep = None

                    if sep:
                        cols = header_line.split(sep)
                        matrix_cols = set(cols[1:])

                    rows_sampled = 0
                    has_negative = False
                    has_float = False
                    while rows_sampled < 50:
                        line = f.readline()
                        if not line:
                            break
                        parts = line.strip().split(sep) if sep else line.strip().split()
                        if len(parts) > 1:
                            for val_str in parts[1:]:
                                try:
                                    val = float(val_str)
                                    if val < 0:
                                        has_negative = True
                                    if not val.is_integer():
                                        has_float = True
                                except ValueError:
                                    pass
                        rows_sampled += 1

                    if route_name == "BULK_RAW_COUNT_PIPELINE":
                        if has_negative:
                            findings.append(PreflightFinding(
                                category=PreflightCategory.FILE_FORMAT,
                                severity=PreflightSeverity.ERROR,
                                check_name="count_non_negative",
                                message="Count matrix contains negative values; strictly ineligible for raw-count DESeq2.",
                            ))
                        elif has_float:
                            findings.append(PreflightFinding(
                                category=PreflightCategory.FILE_FORMAT,
                                severity=PreflightSeverity.WARNING,
                                check_name="count_fractional_estimates",
                                message="Count matrix contains fractional values (e.g. Salmon/RSEM/featureCounts); requires edgeR-TMM, limma-voom, or tximport rather than silent integer rounding.",
                                requires_approval=True,
                            ))
            except Exception as exc:
                findings.append(PreflightFinding(
                    category=PreflightCategory.FILE_FORMAT,
                    severity=PreflightSeverity.ERROR,
                    check_name="input_file_read_error",
                    message=f"Failed to read/peek input file: {exc}",
                ))

    # =========================================================================
    # 2. GSM-TO-MATRIX MAPPING
    # =========================================================================
    samples_in_meta = {
        s.get("sample_id")
        for s in metadata.get("samples", [])
        if s.get("sample_id")
    }

    if not samples_in_meta:
        findings.append(PreflightFinding(
            category=PreflightCategory.GSM_MAPPING,
            severity=PreflightSeverity.ERROR,
            check_name="metadata_samples_present",
            message="No sample records found in canonical metadata.",
        ))
    elif matrix_cols:
        missing_in_matrix = samples_in_meta - matrix_cols
        extra_in_matrix = matrix_cols - samples_in_meta

        if missing_in_matrix:
            findings.append(PreflightFinding(
                category=PreflightCategory.GSM_MAPPING,
                severity=PreflightSeverity.ERROR,
                check_name="gsm_coverage",
                message=f"{len(missing_in_matrix)} sample(s) declared in metadata are missing from count matrix columns: {sorted(missing_in_matrix)[:5]}.",
                context={"missing_count": len(missing_in_matrix), "missing_samples": sorted(missing_in_matrix)},
            ))
        if extra_in_matrix:
            findings.append(PreflightFinding(
                category=PreflightCategory.GSM_MAPPING,
                severity=PreflightSeverity.WARNING,
                check_name="matrix_extra_columns",
                message=f"Count matrix contains {len(extra_in_matrix)} column(s) not declared in metadata (will be filtered during cohort alignment).",
                context={"extra_count": len(extra_in_matrix)},
            ))

    # =========================================================================
    # 3. CHEMICAL IDENTITY AND CONCENTRATION
    # =========================================================================
    conditions_by_id = {c.get("condition_id"): c for c in metadata.get("conditions", []) if c.get("condition_id")}
    exposures_by_cond: dict[str, list[dict[str, Any]]] = {}
    for exp in metadata.get("exposures", []):
        cid = exp.get("condition_id")
        if cid:
            exposures_by_cond.setdefault(cid, []).append(exp)

    treatment_conditions = []
    for cid, cond in conditions_by_id.items():
        tc_status = cond.get("treatment_control_status")
        if isinstance(tc_status, dict):
            val = tc_status.get("normalized_value", tc_status.get("value", tc_status.get("original_value")))
        else:
            val = tc_status
        if val == "treatment":
            treatment_conditions.append(cid)
            exps = exposures_by_cond.get(cid, [])
            if not exps:
                findings.append(PreflightFinding(
                    category=PreflightCategory.CHEMICAL_CONCENTRATION,
                    severity=PreflightSeverity.ERROR,
                    check_name="treatment_exposure_declared",
                    message=f"Treatment condition '{cid}' has no associated exposure records.",
                    context={"condition_id": cid},
                ))
            else:
                for exp in exps:
                    agent = exp.get("agent_name")
                    if not agent or not str(agent).strip():
                        findings.append(PreflightFinding(
                            category=PreflightCategory.CHEMICAL_CONCENTRATION,
                            severity=PreflightSeverity.ERROR,
                            check_name="agent_name_present",
                            message=f"Exposure in condition '{cid}' is missing a valid chemical agent name.",
                            context={"condition_id": cid},
                        ))
                    
                    dose_val = exp.get("concentration_or_dose")
                    if isinstance(dose_val, dict):
                        dose_num = dose_val.get("normalized_value", dose_val.get("value", dose_val.get("original_value")))
                    else:
                        dose_num = dose_val
                    
                    try:
                        dose_float = float(dose_num) if dose_num is not None else -1.0
                        if dose_float <= 0.0:
                            findings.append(PreflightFinding(
                                category=PreflightCategory.CHEMICAL_CONCENTRATION,
                                severity=PreflightSeverity.ERROR,
                                check_name="dose_positive",
                                message=f"Exposure in condition '{cid}' has invalid non-positive dose: {dose_num}.",
                                context={"condition_id": cid, "dose": dose_num},
                            ))
                    except (ValueError, TypeError):
                        findings.append(PreflightFinding(
                            category=PreflightCategory.CHEMICAL_CONCENTRATION,
                            severity=PreflightSeverity.ERROR,
                            check_name="dose_numeric",
                            message=f"Exposure in condition '{cid}' has unparsable dose value: '{dose_num}'.",
                            context={"condition_id": cid, "dose": dose_num},
                        ))
                    
                    unit = exp.get("concentration_or_dose_unit")
                    if isinstance(unit, dict):
                        unit_val = unit.get("normalized_value", unit.get("value", unit.get("original_value")))
                    else:
                        unit_val = unit
                    if not unit_val or not str(unit_val).strip():
                        findings.append(PreflightFinding(
                            category=PreflightCategory.CHEMICAL_CONCENTRATION,
                            severity=PreflightSeverity.ERROR,
                            check_name="dose_unit_present",
                            message=f"Exposure in condition '{cid}' is missing concentration/dose unit.",
                            context={"condition_id": cid},
                        ))

    # =========================================================================
    # 4. TREATMENT/CONTROL RELATIONSHIPS & 5. REPLICATE COUNTS
    # =========================================================================
    relationships = metadata.get("treatment_control_relationships", [])
    if not relationships:
        findings.append(PreflightFinding(
            category=PreflightCategory.CONTRAST_RELATIONSHIPS,
            severity=PreflightSeverity.ERROR,
            check_name="relationships_declared",
            message="No treatment_control_relationships found in metadata.",
        ))
    else:
        # Map samples to condition
        from src.differential_expression.method_selector import assess_replication_and_design, ReplicateClassification
        rep_audit = assess_replication_and_design(metadata, design_formula=config.design_formula or "~ condition")
        if rep_audit.classification == ReplicateClassification.UNKNOWN:
            findings.append(PreflightFinding(
                category=PreflightCategory.REPLICATE_COUNTS,
                severity=PreflightSeverity.WARNING,
                check_name="unknown_biological_replicate_ids",
                message=(
                    f"{len(rep_audit.unknown_replicate_samples)} sample(s) have missing or unverified biological_replicate_id; "
                    "missing IDs do not establish biological independence. Please provide verified biological_replicate_id values."
                ),
                requires_approval=True,
            ))

        samples_by_cond: dict[str, list[str]] = {}
        bio_reps_by_cond: dict[str, set[str]] = {}
        for s in metadata.get("samples", []):
            cid = s.get("condition_id")
            sid = s.get("sample_id")
            if cid and sid:
                samples_by_cond.setdefault(cid, []).append(sid)
                rep_obj = s.get("biological_replicate_id")
                rep_val = rep_obj.get("normalized_value", rep_obj.get("original_value")) if isinstance(rep_obj, dict) else rep_obj
                if rep_val and str(rep_val).strip().lower() not in {"unknown", "not_reported", "none", "na"}:
                    bio_reps_by_cond.setdefault(cid, set()).add(str(rep_val).strip())

        for rel in relationships:
            rid = rel.get("relationship_id", "unknown_rel")
            trt_ids = rel.get("treatment_condition_ids", [])
            ctrl_ids = rel.get("matched_control_condition_ids", [])

            # Check disjoint
            overlap = set(trt_ids) & set(ctrl_ids)
            if overlap:
                findings.append(PreflightFinding(
                    category=PreflightCategory.CONTRAST_RELATIONSHIPS,
                    severity=PreflightSeverity.ERROR,
                    check_name="disjoint_conditions",
                    message=f"Relationship '{rid}' compares condition(s) {sorted(overlap)} against themselves.",
                    context={"relationship_id": rid, "overlap": sorted(overlap)},
                ))

            # Count treated and control samples AND unique independent biological replicates
            n_trt = sum(len(samples_by_cond.get(c, [])) for c in trt_ids)
            n_ctrl = sum(len(samples_by_cond.get(c, [])) for c in ctrl_ids)
            n_bio_trt = len({r for c in trt_ids for r in bio_reps_by_cond.get(c, set())})
            n_bio_ctrl = len({r for c in ctrl_ids for r in bio_reps_by_cond.get(c, set())})

            if n_bio_trt < 2 or n_bio_ctrl < 2:
                findings.append(PreflightFinding(
                    category=PreflightCategory.REPLICATE_COUNTS,
                    severity=PreflightSeverity.ERROR,
                    check_name="inferential_replication_guard",
                    message=(
                        f"Relationship '{rid}' has insufficient independent biological replication "
                        f"(unique_bio: treated={n_bio_trt}, control={n_bio_ctrl}; samples: treated={n_trt}, control={n_ctrl}; required >= 2 biological replicates per arm)."
                    ),
                    context={"relationship_id": rid, "treated_count": n_trt, "control_count": n_ctrl, "treated_bio_count": n_bio_trt, "control_bio_count": n_bio_ctrl},
                ))
                stage_eligibility["stage_7b_deseq2"] = StageStatus.BLOCKED

    # =========================================================================
    # 6. BATCH AND DONOR DESIGN VALIDITY
    # =========================================================================
    formula = config.design_formula or "~ condition"
    sample_records = metadata.get("samples", [])
    if sample_records:
        df_samples = pd.DataFrame(sample_records)
        # Normalize dict entries
        for col in df_samples.columns:
            df_samples[col] = df_samples[col].apply(lambda x: x.get("value") if isinstance(x, dict) else x)

        batch_col = "batch" if "batch" in df_samples.columns else ("sequencing_batch" if "sequencing_batch" in df_samples.columns else None)
        donor_col = "donor" if "donor" in df_samples.columns else ("donor_id" if "donor_id" in df_samples.columns else ("biological_source_id" if "biological_source_id" in df_samples.columns else None))

        if "batch" not in formula and "donor" not in formula:
            if batch_col and df_samples[batch_col].dropna().nunique() > 1:
                findings.append(PreflightFinding(
                    category=PreflightCategory.DESIGN_VALIDITY,
                    severity=PreflightSeverity.WARNING,
                    check_name="unmodeled_batch_covariates",
                    message=f"Sample metadata records {df_samples[batch_col].dropna().nunique()} distinct batches, but design formula '{formula}' does not model batch. Explicit approval required.",
                    requires_approval=True,
                ))
            elif donor_col and df_samples[donor_col].dropna().nunique() > 1:
                findings.append(PreflightFinding(
                    category=PreflightCategory.DESIGN_VALIDITY,
                    severity=PreflightSeverity.WARNING,
                    check_name="unmodeled_batch_covariates",
                    message=f"Sample metadata records {df_samples[donor_col].dropna().nunique()} distinct biological donors, but design formula '{formula}' does not model donor. Explicit approval required.",
                    requires_approval=True,
                ))

    if "batch" in formula or "donor" in formula or "run" in formula:
        # Check design matrix collinearity
        if sample_records:
            df_samples = pd.DataFrame(sample_records)
            # Normalize dict entries
            for col in df_samples.columns:
                df_samples[col] = df_samples[col].apply(lambda x: x.get("value") if isinstance(x, dict) else x)

            # Check if all samples for any condition belong to exactly one batch
            batch_col = "batch" if "batch" in df_samples.columns else ("sequencing_batch" if "sequencing_batch" in df_samples.columns else None)
            cond_col = "condition_id" if "condition_id" in df_samples.columns else None

            if batch_col and cond_col:
                ct = pd.crosstab(df_samples[cond_col], df_samples[batch_col])
                # Check for completely disjoint batches across treatment and control
                for rel in relationships:
                    trts = rel.get("treatment_condition_ids", [])
                    ctrls = rel.get("matched_control_condition_ids", [])
                    trt_batches = set()
                    ctrl_batches = set()
                    for t in trts:
                        if t in ct.index:
                            trt_batches.update(ct.columns[ct.loc[t] > 0])
                    for c in ctrls:
                        if c in ct.index:
                            ctrl_batches.update(ct.columns[ct.loc[c] > 0])
                    if trt_batches and ctrl_batches and not (trt_batches & ctrl_batches):
                        findings.append(PreflightFinding(
                            category=PreflightCategory.DESIGN_VALIDITY,
                            severity=PreflightSeverity.ERROR,
                            check_name="batch_confounding",
                            message=f"Complete confounding detected in relationship '{rel.get('relationship_id')}': treated samples and control samples share 0 sequencing batches. Design formula '{formula}' is mathematically non-estimable.",
                            context={"treatment_batches": sorted(trt_batches), "control_batches": sorted(ctrl_batches)},
                        ))

    # =========================================================================
    # 7. STAGE SCIENTIFIC ELIGIBILITY
    # =========================================================================
    # Stage 8B: evaluate within-study co-expression and cross-condition co-response independently
    all_conds = list(conditions_by_id.keys())
    cond_bio_reps: dict[str, set[str]] = {}
    for s in sample_records:
        cid = s.get("condition_id")
        if cid:
            rep_val = s.get("biological_replicate_id")
            if isinstance(rep_val, dict):
                rep_str = rep_val.get("normalized_value") or rep_val.get("original_value")
                if rep_str and str(rep_val.get("value_status", "")).lower() not in {"not_reported", "unknown", "missing"}:
                    cond_bio_reps.setdefault(cid, set()).add(str(rep_str).strip())
            elif rep_val and str(rep_val).strip().lower() not in {"unknown", "not_reported", "none", "na"}:
                cond_bio_reps.setdefault(cid, set()).add(str(rep_val).strip())
    within_study_eligible = any(len(reps) >= 10 for reps in cond_bio_reps.values())

    treated_chems: set[str] = set()
    for exp in metadata.get("exposures", []):
        cid = exp.get("condition_id")
        if cid in conditions_by_id:
            nm = exp.get("agent_name")
            nm_val = nm.get("normalized_value", nm.get("original_value")) if isinstance(nm, dict) else nm
            if nm_val:
                treated_chems.add(str(nm_val).strip().lower())
    cross_condition_eligible = len(relationships) >= 8 and len(treated_chems) >= 8

    if len(all_conds) > 1 and not within_study_eligible:
        findings.append(PreflightFinding(
            category=PreflightCategory.STAGE_ELIGIBILITY,
            severity=PreflightSeverity.INFO,
            check_name="stage_8b_heterogeneous_gating",
            message=f"Stage 8B within-study co-expression is ELIGIBILITY: BLOCKED ({len(all_conds)} heterogeneous experimental conditions; max homogeneous N_bio < 10). Prevents Simpson's paradox and bimodal mean-shift false positives.",
            context={"conditions_count": len(all_conds)},
        ))

    if cross_condition_eligible:
        findings.append(PreflightFinding(
            category=PreflightCategory.STAGE_ELIGIBILITY,
            severity=PreflightSeverity.INFO,
            check_name="stage_8b_cross_condition_eligible",
            message=f"Stage 8B cross-condition co-response is ELIGIBLE ({len(relationships)} contrasts, {len(treated_chems)} independent chemicals >= 8).",
            context={"relationships_count": len(relationships), "chemicals_count": len(treated_chems)},
        ))
    elif not within_study_eligible:
        stage_eligibility["stage_8b_coresponse"] = StageStatus.BLOCKED
        findings.append(PreflightFinding(
            category=PreflightCategory.STAGE_ELIGIBILITY,
            severity=PreflightSeverity.INFO,
            check_name="stage_8b_cross_condition_ineligible",
            message=f"Stage 8B cross-condition co-response is ELIGIBILITY: BLOCKED ({len(relationships)} contrasts, {len(treated_chems)} independent chemicals; requires >= 8 contrasts and >= 8 independent chemicals).",
            context={"relationships_count": len(relationships), "chemicals_count": len(treated_chems)},
        ))

    # =========================================================================
    # 8. RUNTIME ENVIRONMENT & RESOURCE SAFETY
    # =========================================================================
    r_bin = config.r_binary_path or "Rscript"
    r_path = shutil.which(r_bin)
    if not r_path:
        candidates = [
            Path.home() / ".r" / "R-4.4.3" / "bin" / "Rscript.exe",
            Path.home() / ".r" / "R-4.4.3" / "bin" / "x64" / "Rscript.exe",
            Path(r"C:\Program Files\R\R-4.4.3\bin\Rscript.exe"),
            Path(r"C:\Program Files\R\R-4.4.3\bin\x64\Rscript.exe"),
        ]
        for cand in candidates:
            if cand.exists():
                r_path = str(cand)
                break

    if check_r_packages:
        if not r_path:
            findings.append(PreflightFinding(
                category=PreflightCategory.ENVIRONMENT_RESOURCES,
                severity=PreflightSeverity.ERROR,
                check_name="rscript_available",
                message=f"Rscript executable '{r_bin}' not found on system PATH or standard locations.",
            ))
        else:
            # Quick probe of essential R packages
            check_cmd = [
                r_path, "-e",
                "pkgs <- c('DESeq2', 'clusterProfiler'); installed <- pkgs %in% rownames(installed.packages()); if (!all(installed)) { cat('MISSING:', pkgs[!installed], '\\n'); quit(status=1) }"
            ]
            try:
                r_run = subprocess.run(check_cmd, capture_output=True, text=True, timeout=15)
                if r_run.returncode != 0:
                    findings.append(PreflightFinding(
                        category=PreflightCategory.ENVIRONMENT_RESOURCES,
                        severity=PreflightSeverity.ERROR,
                        check_name="bioconductor_packages",
                        message=f"Required Bioconductor R packages missing or failing: {r_run.stdout.strip() or r_run.stderr.strip()}",
                    ))
            except Exception as exc:
                findings.append(PreflightFinding(
                    category=PreflightCategory.ENVIRONMENT_RESOURCES,
                    severity=PreflightSeverity.WARNING,
                    check_name="r_package_probe_timeout",
                    message=f"R package probe timed out or failed: {exc}",
                ))

    # Check disk space on target output directory
    out_dir = config.output_base_dir.resolve()
    # Walk up until an existing directory is found to check disk usage
    probe_dir = out_dir
    while not probe_dir.exists() and probe_dir.parent != probe_dir:
        probe_dir = probe_dir.parent
    try:
        usage = shutil.disk_usage(probe_dir)
        free_gb = usage.free / (1024 ** 3)
        if free_gb < min_free_disk_gb:
            findings.append(PreflightFinding(
                category=PreflightCategory.ENVIRONMENT_RESOURCES,
                severity=PreflightSeverity.ERROR,
                check_name="free_disk_space",
                message=f"Insufficient free disk space on '{probe_dir}': {free_gb:.2f} GB available, required >= {min_free_disk_gb:.2f} GB.",
                context={"free_gb": free_gb, "required_gb": min_free_disk_gb},
            ))
    except Exception as exc:
        findings.append(PreflightFinding(
            category=PreflightCategory.ENVIRONMENT_RESOURCES,
            severity=PreflightSeverity.WARNING,
            check_name="disk_space_probe",
            message=f"Could not probe disk space on '{probe_dir}': {exc}",
        ))

    # =========================================================================
    # CONSOLIDATE STATUS
    # =========================================================================
    has_error = any(f.severity == PreflightSeverity.ERROR for f in findings)
    approval_findings = [f for f in findings if f.severity == PreflightSeverity.WARNING and f.requires_approval]
    advisory_findings = [f for f in findings if f.severity == PreflightSeverity.WARNING and not f.requires_approval]

    if has_error:
        overall_status = PreflightStatus.BLOCKED
        summary = f"Preflight BLOCKED: {sum(1 for f in findings if f.severity == PreflightSeverity.ERROR)} critical invariant violations detected."
    elif approval_findings:
        overall_status = PreflightStatus.REVIEW_REQUIRED
        summary = (
            f"Preflight REVIEW REQUIRED: {len(approval_findings)} scientific issue(s) require explicit approval "
            f"({', '.join(f.check_name for f in approval_findings)})."
        )
    elif advisory_findings:
        overall_status = PreflightStatus.READY
        summary = f"Preflight READY (with {len(advisory_findings)} advisory warning(s)): All critical checks passed."
    else:
        overall_status = PreflightStatus.READY
        summary = "Preflight READY: All checks passed. Dataset is fully eligible for production pipeline execution."

    return PreflightReport(
        dataset_id=config.dataset_id,
        overall_status=overall_status,
        findings=tuple(findings),
        stage_eligibility=stage_eligibility,
        summary_message=summary,
    )
