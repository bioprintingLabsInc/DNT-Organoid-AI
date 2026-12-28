"""Evidence-weighted AOP Key Event scoring and chemical-level summarization."""

from __future__ import annotations

from typing import Any, Iterable

import pandas as pd

from src.aop.models import AOPGenePathwayMapping, EvidenceDirectness, KeyEventScore

DIRECTNESS_WEIGHTS: dict[str, float] = {
    EvidenceDirectness.DIRECT_EVIDENCE.value: 1.0,
    EvidenceDirectness.INDIRECT_ASSOCIATION.value: 0.5,
    EvidenceDirectness.UNSUPPORTED.value: 0.0,
}


def compute_key_event_scores(
    contrast_id: str,
    dataset_id: str,
    canon_key: str,
    mappings: Iterable[AOPGenePathwayMapping],
    mapped_hits: list[dict[str, Any]],
    exclude_cohort_overlapping_evidence: bool = True,
) -> list[KeyEventScore]:
    """Compute evidence-weighted KE scores from mapped gene/GO/KEGG hits."""
    mapping_by_id = {m.mapping_id: m for m in mappings}
    scores: list[KeyEventScore] = []

    for hit in mapped_hits:
        m = mapping_by_id[str(hit["mapping_id"])]
        if exclude_cohort_overlapping_evidence and m.study_overlap_flag:
            weight = 0.0
            overlap_excluded = True
        else:
            weight = DIRECTNESS_WEIGHTS.get(str(hit["evidence_directness"]), 0.0)
            overlap_excluded = False

        n_deg = len(hit["matched_genes"])
        n_go = len(hit["matched_go_terms"])
        n_kegg = len(hit["matched_kegg_terms"])
        denom = max(len(m.gene_symbols) + len(m.go_bp_ids) + len(m.kegg_ids), 1)
        raw_fraction = min((n_deg + n_go + n_kegg) / denom, 1.0)
        weighted = round(raw_fraction * weight, 6)

        human_only = weighted if m.human_relevance_verified else 0.0
        direct_score = weighted if hit["evidence_directness"] == EvidenceDirectness.DIRECT_EVIDENCE.value else 0.0
        indirect_score = weighted if hit["evidence_directness"] == EvidenceDirectness.INDIRECT_ASSOCIATION.value else 0.0

        uncertainty_parts: list[str] = []
        if not m.human_relevance_verified:
            uncertainty_parts.append(f"non_human_evidence:{m.species_context}")
        if m.conflicting_evidence_note:
            uncertainty_parts.append(m.conflicting_evidence_note)
        if n_deg == 0 and n_go == 0 and n_kegg == 0:
            uncertainty_parts.append("no_transcriptomic_overlap_observed")

        scores.append(
            KeyEventScore(
                contrast_id=contrast_id,
                dataset_id=dataset_id,
                canon_key=canon_key,
                aop_id=m.aop_id,
                event_id=m.event_id,
                event_type=m.event_type,
                dnt_process=m.dnt_process,
                evidence_weighted_score=weighted,
                human_only_score=human_only,
                direct_evidence_score=direct_score,
                indirect_evidence_score=indirect_score,
                n_matched_degs=n_deg,
                n_matched_go_bp=n_go,
                n_matched_kegg=n_kegg,
                non_human_evidence_included=not m.human_relevance_verified,
                study_overlap_excluded=overlap_excluded,
                missing_or_conflicting_evidence=" | ".join(uncertainty_parts),
            )
        )
    return scores


def summarize_chemical_aop_evidence(score_rows: list[dict[str, Any]]) -> pd.DataFrame:
    """Aggregate contrast-level Key Event scores to chemical-level interpretable summaries."""
    if not score_rows:
        return pd.DataFrame(
            columns=[
                "canon_key",
                "aop_id",
                "dnt_process",
                "n_contrasts",
                "mean_evidence_weighted_score",
                "mean_human_only_score",
                "max_evidence_weighted_score",
                "total_matched_degs",
                "total_matched_go_bp",
                "total_matched_kegg",
                "interpretation_status",
            ]
        )
    df = pd.DataFrame(score_rows)
    grouped = (
        df.groupby(["canon_key", "aop_id", "dnt_process"], as_index=False)
        .agg(
            n_contrasts=("contrast_id", "nunique"),
            mean_evidence_weighted_score=("evidence_weighted_score", "mean"),
            mean_human_only_score=("human_only_score", "mean"),
            max_evidence_weighted_score=("evidence_weighted_score", "max"),
            total_matched_degs=("n_matched_degs", "sum"),
            total_matched_go_bp=("n_matched_go_bp", "sum"),
            total_matched_kegg=("n_matched_kegg", "sum"),
        )
    )
    grouped["interpretation_status"] = "PUTATIVE_TRANSCRIPTOMIC_PERTURBATION_NOT_EXPERIMENTAL_AOP_PROOF"
    return grouped
