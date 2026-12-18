"""Universal, Provenance-Aware Statistical Method Selector & Replication Validator.

Deterministically routes any RNA-seq or DEG dataset (training or user submission)
to the scientifically appropriate differential expression methodology without
dataset-specific hardcoding, silent fractional rounding, or unverified replicate assumptions.
"""

from __future__ import annotations

from dataclasses import dataclass
from enum import StrEnum
from typing import Any, Sequence

import numpy as np
import pandas as pd


class InputScale(StrEnum):
    RAW_INTEGER_COUNTS = "RAW_INTEGER_COUNTS"
    FRACTIONAL_ESTIMATED_COUNTS = "FRACTIONAL_ESTIMATED_COUNTS"
    TRANSCRIPT_WITH_EFFECTIVE_LENGTH = "TRANSCRIPT_WITH_EFFECTIVE_LENGTH"
    NORMALIZED_CONTINUOUS = "NORMALIZED_CONTINUOUS"
    PRECOMPUTED_DEG_TABLE = "PRECOMPUTED_DEG_TABLE"
    UNKNOWN = "UNKNOWN"


class ReplicateClassification(StrEnum):
    BIOLOGICAL = "BIOLOGICAL"
    TECHNICAL = "TECHNICAL"
    UNKNOWN = "UNKNOWN"


class StatisticalMethodChoice(StrEnum):
    DESEQ2_TXIMPORT_WALD = "deseq2_tximport_wald"
    DESEQ2_WALD = "deseq2_wald"
    EDGER_TMM_QLF = "edger_tmm_qlf"
    LIMMA_VOOM_MOR_V1 = "limma_voom_mor_v1"
    LIMMA_TREND = "limma_trend"
    PRECOMPUTED_DEG_INGESTION = "precomputed_deg_ingestion"
    BLOCKED_NEEDS_USER_INPUT = "blocked_needs_user_input"


@dataclass(frozen=True, slots=True)
class MatrixProvenanceAudit:
    observed_scale: InputScale
    has_negative_values: bool
    has_non_finite_values: bool
    fractional_cell_count: int
    total_numeric_cells: int
    size_factor_std: float | None
    is_already_library_normalized: bool
    provenance_conflicts: tuple[str, ...]


@dataclass(frozen=True, slots=True)
class ReplicationAudit:
    classification: ReplicateClassification
    unique_bio_replicates_by_condition: dict[str, int]
    total_samples_by_condition: dict[str, int]
    unknown_replicate_samples: tuple[str, ...]
    has_multi_donor_contrasts: bool
    has_unmodeled_batch: bool
    has_confounded_batch: bool
    has_repeated_donor_measures: bool
    findings: tuple[str, ...]
    missing_metadata_requests: tuple[str, ...]


@dataclass(frozen=True, slots=True)
class MethodSelectionDecision:
    selected_method: StatisticalMethodChoice
    is_training_eligible: bool
    is_exploratory_only: bool
    requires_user_input: bool
    missing_metadata_requests: tuple[str, ...]
    user_facing_explanation: str
    rationale: str
    limitations: tuple[str, ...]


def verify_matrix_numeric_provenance(
    matrix_df: pd.DataFrame | None,
    declared_scale: InputScale = InputScale.UNKNOWN,
    is_log_transformed: bool | None = None,
    has_effective_length: bool = False,
) -> MatrixProvenanceAudit:
    """Inspect numeric matrix properties and detect provenance conflicts without silent rounding."""
    if declared_scale == InputScale.PRECOMPUTED_DEG_TABLE:
        return MatrixProvenanceAudit(
            observed_scale=InputScale.PRECOMPUTED_DEG_TABLE,
            has_negative_values=False,
            has_non_finite_values=False,
            fractional_cell_count=0,
            total_numeric_cells=0,
            size_factor_std=None,
            is_already_library_normalized=False,
            provenance_conflicts=(),
        )
    if has_effective_length:
        return MatrixProvenanceAudit(
            observed_scale=InputScale.TRANSCRIPT_WITH_EFFECTIVE_LENGTH,
            has_negative_values=False,
            has_non_finite_values=False,
            fractional_cell_count=0,
            total_numeric_cells=0,
            size_factor_std=None,
            is_already_library_normalized=False,
            provenance_conflicts=(),
        )
    if matrix_df is None or matrix_df.empty:
        return MatrixProvenanceAudit(
            observed_scale=InputScale.UNKNOWN,
            has_negative_values=False,
            has_non_finite_values=False,
            fractional_cell_count=0,
            total_numeric_cells=0,
            size_factor_std=None,
            is_already_library_normalized=False,
            provenance_conflicts=("Expression matrix is empty or unavailable for provenance verification.",),
        )

    num = matrix_df.select_dtypes(include=[np.number])
    vals = num.values
    total_cells = int(vals.size)
    non_finite = bool(not np.all(np.isfinite(vals))) if total_cells > 0 else False
    has_neg = bool(np.any(vals < 0)) if total_cells > 0 else False
    frac_cells = int(np.sum(np.abs(vals - np.round(vals)) > 1e-6)) if total_cells > 0 else 0

    sf_std: float | None = None
    already_norm = False
    if not has_neg and not non_finite and num.shape[1] >= 2:
        nz = num[(num > 0).all(axis=1)]
        if len(nz) >= 10:
            gm = np.exp(np.log(nz).mean(axis=1))
            sf = (nz.div(gm, axis=0)).median(axis=0)
            sf_std = float(sf.std())
            if sf_std < 1e-3:
                already_norm = True

    conflicts: list[str] = []
    if non_finite:
        conflicts.append("Matrix contains NaN or infinite values.")
    if has_neg and not is_log_transformed:
        conflicts.append("Matrix contains negative values without declared log-transformed scale.")

    if declared_scale == InputScale.RAW_INTEGER_COUNTS and frac_cells > 0:
        conflicts.append(
            f"Matrix declared as RAW_INTEGER_COUNTS contains {frac_cells} fractional cells; silent rounding is prohibited."
        )
    if declared_scale in (InputScale.RAW_INTEGER_COUNTS, InputScale.FRACTIONAL_ESTIMATED_COUNTS) and already_norm:
        conflicts.append(
            f"Matrix declared as unnormalized counts has equalized median-of-ratios size factors (std={sf_std:.6f}); "
            "it appears to be already library-size-normalized."
        )

    if has_neg and is_log_transformed:
        obs_scale = InputScale.NORMALIZED_CONTINUOUS
    elif already_norm or declared_scale == InputScale.NORMALIZED_CONTINUOUS:
        obs_scale = InputScale.NORMALIZED_CONTINUOUS
    elif frac_cells > 0:
        obs_scale = InputScale.FRACTIONAL_ESTIMATED_COUNTS
    elif declared_scale != InputScale.UNKNOWN:
        obs_scale = declared_scale
    else:
        obs_scale = InputScale.RAW_INTEGER_COUNTS

    return MatrixProvenanceAudit(
        observed_scale=obs_scale,
        has_negative_values=has_neg,
        has_non_finite_values=non_finite,
        fractional_cell_count=frac_cells,
        total_numeric_cells=total_cells,
        size_factor_std=sf_std,
        is_already_library_normalized=already_norm,
        provenance_conflicts=tuple(conflicts),
    )


def assess_replication_and_design(
    metadata: dict[str, Any],
    design_formula: str = "~ condition",
) -> ReplicationAudit:
    """Distinguish biological, technical, and unknown replicates; detect batch/donor issues."""
    samples = metadata.get("samples", [])
    relationships = metadata.get("treatment_control_relationships", [])

    bio_by_cond: dict[str, set[str]] = {}
    tot_by_cond: dict[str, int] = {}
    donors_by_cond: dict[str, set[str]] = {}
    batches_by_cond: dict[str, set[str]] = {}
    unknown_samples: list[str] = []
    tech_flagged = False

    for s in samples:
        sid = str(s.get("sample_id") or "")
        cid = str(s.get("condition_id") or "")
        if not cid or not sid:
            continue
        tot_by_cond[cid] = tot_by_cond.get(cid, 0) + 1

        rep_type = str(s.get("replicate_type") or "").strip().lower()
        if rep_type == "technical":
            tech_flagged = True

        rep_obj = s.get("biological_replicate_id")
        if isinstance(rep_obj, dict):
            val_status = str(rep_obj.get("value_status") or "").strip().lower()
            rep_val = rep_obj.get("normalized_value") or rep_obj.get("original_value")
            if not rep_val or val_status in {"not_reported", "unknown", "missing"}:
                unknown_samples.append(sid)
            else:
                bio_by_cond.setdefault(cid, set()).add(str(rep_val).strip())
        elif rep_obj and str(rep_obj).strip().lower() not in {"unknown", "not_reported", "none", "na"}:
            bio_by_cond.setdefault(cid, set()).add(str(rep_obj).strip())
        else:
            unknown_samples.append(sid)

        don = s.get("biological_source_id")
        if don:
            donors_by_cond.setdefault(cid, set()).add(str(don).strip())
        bat = s.get("sequencing_batch") or s.get("batch")
        bat_val = bat.get("normalized_value", bat.get("original_value")) if isinstance(bat, dict) else bat
        if bat_val:
            batches_by_cond.setdefault(cid, set()).add(str(bat_val).strip())

    unique_bio_counts = {c: len(bio_by_cond.get(c, set())) for c in tot_by_cond}
    findings: list[str] = []
    missing_reqs: list[str] = []

    if unknown_samples:
        findings.append(
            f"{len(unknown_samples)} sample(s) lack verified biological_replicate_id; missing IDs never imply independence."
        )
        missing_reqs.append("biological_replicate_id for all samples (distinguishing biological vs technical replicates)")

    has_multi_donor = False
    has_repeated_donor = False
    has_unmodeled_batch = False
    has_confounded_batch = False

    all_batches = {b for bs in batches_by_cond.values() for b in bs}
    if len(all_batches) > 1 and "batch" not in design_formula:
        has_unmodeled_batch = True
        findings.append(f"Multiple sequencing batches detected ({len(all_batches)}) but design '{design_formula}' omits batch.")

    for rel in relationships:
        trts = rel.get("treatment_condition_ids", [])
        ctrls = rel.get("matched_control_condition_ids", [])
        trt_dons = {d for c in trts for d in donors_by_cond.get(c, set())}
        ctrl_dons = {d for c in ctrls for d in donors_by_cond.get(c, set())}
        if len(trt_dons | ctrl_dons) > 1:
            has_multi_donor = True
            if trt_dons & ctrl_dons:
                has_repeated_donor = True
                if "donor" not in design_formula and "biological_source" not in design_formula:
                    findings.append(
                        f"Relationship '{rel.get('relationship_id')}' shares donor(s) across arms without donor blocking or duplicateCorrelation."
                    )

        trt_b = {b for c in trts for b in batches_by_cond.get(c, set())}
        ctrl_b = {b for c in ctrls for b in batches_by_cond.get(c, set())}
        if trt_b and ctrl_b and not (trt_b & ctrl_b):
            has_confounded_batch = True
            findings.append(f"Batch confounding in '{rel.get('relationship_id')}': zero shared batches between treatment and control.")

    any_tech_inflation = tech_flagged or any(
        unique_bio_counts.get(c, 0) < tot_by_cond.get(c, 0) for c in tot_by_cond if not unknown_samples
    )
    if unknown_samples:
        classification = ReplicateClassification.UNKNOWN
    elif any_tech_inflation and any(v < 2 for v in unique_bio_counts.values()):
        classification = ReplicateClassification.TECHNICAL
        findings.append("Technical replicates only (N_bio < 2 per condition); excluded from supervised training.")
    else:
        classification = ReplicateClassification.BIOLOGICAL

    return ReplicationAudit(
        classification=classification,
        unique_bio_replicates_by_condition=unique_bio_counts,
        total_samples_by_condition=tot_by_cond,
        unknown_replicate_samples=tuple(unknown_samples),
        has_multi_donor_contrasts=has_multi_donor,
        has_unmodeled_batch=has_unmodeled_batch,
        has_confounded_batch=has_confounded_batch,
        has_repeated_donor_measures=has_repeated_donor,
        findings=tuple(findings),
        missing_metadata_requests=tuple(missing_reqs),
    )


def select_statistical_method(
    provenance: MatrixProvenanceAudit,
    replication: ReplicationAudit,
    quantification_tool: str = "unknown",
    prefer_edger_for_fractional: bool = True,
) -> MethodSelectionDecision:
    """Deterministically select primary statistical method from verified provenance & replication."""
    limitations: list[str] = list(provenance.provenance_conflicts) + list(replication.findings)
    missing_reqs = list(replication.missing_metadata_requests)

    if provenance.observed_scale == InputScale.UNKNOWN:
        missing_reqs.append("quantification_method and normalization_status (raw integer, fractional estimated, or normalized)")
        return MethodSelectionDecision(
            selected_method=StatisticalMethodChoice.BLOCKED_NEEDS_USER_INPUT,
            is_training_eligible=False,
            is_exploratory_only=False,
            requires_user_input=True,
            missing_metadata_requests=tuple(dict.fromkeys(missing_reqs)),
            user_facing_explanation=(
                "Cannot select a valid statistical method because expression scale/normalization status is unknown. "
                f"Please provide: {', '.join(dict.fromkeys(missing_reqs))}."
            ),
            rationale="Missing essential input provenance.",
            limitations=tuple(limitations),
        )

    if provenance.has_non_finite_values or (provenance.has_negative_values and provenance.observed_scale != InputScale.NORMALIZED_CONTINUOUS):
        return MethodSelectionDecision(
            selected_method=StatisticalMethodChoice.BLOCKED_NEEDS_USER_INPUT,
            is_training_eligible=False,
            is_exploratory_only=False,
            requires_user_input=True,
            missing_metadata_requests=("valid finite expression matrix and scale declaration",),
            user_facing_explanation="Input matrix contains non-finite or invalid negative values for the declared scale.",
            rationale="Invalid numeric matrix.",
            limitations=tuple(limitations),
        )

    if replication.has_confounded_batch:
        return MethodSelectionDecision(
            selected_method=StatisticalMethodChoice.BLOCKED_NEEDS_USER_INPUT,
            is_training_eligible=False,
            is_exploratory_only=False,
            requires_user_input=False,
            missing_metadata_requests=(),
            user_facing_explanation="Treatment and control share zero sequencing batches; treatment effect is mathematically non-estimable.",
            rationale="Complete batch confounding.",
            limitations=tuple(limitations),
        )

    if provenance.provenance_conflicts:
        missing_reqs.append("clarification of matrix quantification_method, normalization_status, and expression_scale")
        return MethodSelectionDecision(
            selected_method=StatisticalMethodChoice.BLOCKED_NEEDS_USER_INPUT,
            is_training_eligible=False,
            is_exploratory_only=False,
            requires_user_input=True,
            missing_metadata_requests=tuple(dict.fromkeys(missing_reqs)),
            user_facing_explanation=(
                "Provenance conflict detected; inferential analysis blocked to prevent invalid modeling: "
                + "; ".join(provenance.provenance_conflicts)
            ),
            rationale="Matrix provenance conflict.",
            limitations=tuple(limitations),
        )

    # Deterministic method routing by verified scale
    q_low = quantification_tool.strip().lower()
    if provenance.observed_scale == InputScale.PRECOMPUTED_DEG_TABLE:
        method = StatisticalMethodChoice.PRECOMPUTED_DEG_INGESTION
        rationale = "Precomputed differential expression table ingested directly."
    elif provenance.observed_scale == InputScale.TRANSCRIPT_WITH_EFFECTIVE_LENGTH:
        method = StatisticalMethodChoice.DESEQ2_TXIMPORT_WALD
        rationale = "Transcript-level quantifications with EffectiveLength -> tximport + DESeq2 average-transcript-length offsets."
    elif provenance.observed_scale == InputScale.NORMALIZED_CONTINUOUS:
        method = StatisticalMethodChoice.LIMMA_TREND
        rationale = "Already-normalized continuous expression -> log2(x+1) without repeat depth normalization + limma-trend (eBayes trend=TRUE, robust=TRUE)."
    elif provenance.observed_scale == InputScale.FRACTIONAL_ESTIMATED_COUNTS:
        if "rsem" in q_low or "featurecounts" in q_low or not prefer_edger_for_fractional:
            method = StatisticalMethodChoice.LIMMA_VOOM_MOR_V1
            rationale = "Unnormalized fractional/estimated gene counts without EffectiveLength -> limma-voom (no integer rounding)."
        else:
            method = StatisticalMethodChoice.EDGER_TMM_QLF
            rationale = "Unnormalized fractional/estimated gene counts without EffectiveLength -> edgeR-TMM quasi-likelihood (no integer rounding)."
    else:
        method = StatisticalMethodChoice.DESEQ2_WALD
        rationale = "Unnormalized integer count matrix -> DESeq2 Wald negative-binomial model."

    # Training eligibility & exploratory-only enforcement
    if replication.classification == ReplicateClassification.UNKNOWN:
        return MethodSelectionDecision(
            selected_method=method,
            is_training_eligible=False,
            is_exploratory_only=True,
            requires_user_input=True,
            missing_metadata_requests=tuple(dict.fromkeys(missing_reqs)),
            user_facing_explanation=(
                "Biological replicate IDs are missing or unverified for one or more samples. "
                "Please provide verified biological_replicate_id values to establish biological independence before supervised training."
            ),
            rationale=rationale,
            limitations=tuple(limitations),
        )

    under_rep = any(v < 2 for v in replication.unique_bio_replicates_by_condition.values()) if replication.unique_bio_replicates_by_condition else True
    if replication.classification == ReplicateClassification.TECHNICAL or under_rep:
        return MethodSelectionDecision(
            selected_method=method,
            is_training_eligible=False,
            is_exploratory_only=True,
            requires_user_input=False,
            missing_metadata_requests=(),
            user_facing_explanation=(
                "Dataset has < 2 independent biological replicates per condition (technical replicates only); "
                "retained for exploratory analysis and excluded from supervised training."
            ),
            rationale=rationale,
            limitations=tuple(limitations),
        )

    return MethodSelectionDecision(
        selected_method=method,
        is_training_eligible=True,
        is_exploratory_only=False,
        requires_user_input=bool(missing_reqs),
        missing_metadata_requests=tuple(dict.fromkeys(missing_reqs)),
        user_facing_explanation="Provenance and independent biological replication verified.",
        rationale=rationale,
        limitations=tuple(limitations),
    )
