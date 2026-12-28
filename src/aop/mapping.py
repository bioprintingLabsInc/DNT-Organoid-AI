"""Standardization and mapping of transcriptomic gene/pathway results to AOP Key Events."""

from __future__ import annotations

import re
from typing import Iterable

import pandas as pd

from src.aop.models import AOPGenePathwayMapping, EvidenceDirectness


def standardize_gene_symbol(symbol: str | None) -> str:
    """Normalize gene symbol to uppercase trimmed identifier."""
    if not symbol:
        return ""
    return str(symbol).strip().upper()


def standardize_go_id(go_id: str | None) -> str:
    """Normalize GO identifier to uppercase GO:XXXXXXX format."""
    if not go_id:
        return ""
    s = str(go_id).strip().upper()
    m = re.search(r"GO:\d{7}", s)
    return m.group(0) if m else s


def standardize_kegg_id(kegg_id: str | None) -> str:
    """Normalize KEGG pathway identifier (e.g., hsa04110)."""
    if not kegg_id:
        return ""
    s = str(kegg_id).strip().lower()
    m = re.search(r"hsa\d{5}", s)
    return m.group(0) if m else s


def map_contrast_tables_to_aop_events(
    mappings: Iterable[AOPGenePathwayMapping],
    sig_genes: Iterable[str] = (),
    sig_go_ids: Iterable[str] = (),
    sig_go_descriptions: Iterable[str] = (),
    sig_kegg_ids: Iterable[str] = (),
    sig_kegg_descriptions: Iterable[str] = (),
) -> list[dict[str, object]]:
    """Map significant DEGs, GO BP terms, and KEGG pathways to curated AOP Key Events."""
    gene_set = {standardize_gene_symbol(g) for g in sig_genes if standardize_gene_symbol(g)}
    go_id_set = {standardize_go_id(g) for g in sig_go_ids if standardize_go_id(g)}
    go_desc_list = [str(d).strip().lower() for d in sig_go_descriptions if str(d).strip()]
    kegg_id_set = {standardize_kegg_id(k) for k in sig_kegg_ids if standardize_kegg_id(k)}
    kegg_desc_list = [str(d).strip().lower() for d in sig_kegg_descriptions if str(d).strip()]

    results: list[dict[str, object]] = []
    for m in mappings:
        if m.evidence_directness == EvidenceDirectness.UNSUPPORTED:
            results.append(
                {
                    "mapping_id": m.mapping_id,
                    "aop_id": m.aop_id,
                    "event_id": m.event_id,
                    "event_type": m.event_type,
                    "dnt_process": m.dnt_process,
                    "matched_genes": (),
                    "matched_go_terms": (),
                    "matched_kegg_terms": (),
                    "evidence_directness": str(m.evidence_directness),
                    "human_relevance_verified": m.human_relevance_verified,
                    "study_overlap_flag": m.study_overlap_flag,
                    "conflicting_evidence_note": m.conflicting_evidence_note,
                }
            )
            continue

        matched_genes = tuple(sorted(g for g in m.gene_symbols if g.upper() in gene_set))
        matched_go_ids = {g for g in m.go_bp_ids if g.upper() in go_id_set}
        matched_go_kw = {
            kw for kw in m.go_bp_keywords if any(kw.lower() in desc for desc in go_desc_list)
        }
        matched_kegg_ids = {k for k in m.kegg_ids if k.lower() in kegg_id_set}
        matched_kegg_kw = {
            kw for kw in m.kegg_keywords if any(kw.lower() in desc for desc in kegg_desc_list)
        }

        results.append(
            {
                "mapping_id": m.mapping_id,
                "aop_id": m.aop_id,
                "event_id": m.event_id,
                "event_type": m.event_type,
                "dnt_process": m.dnt_process,
                "matched_genes": matched_genes,
                "matched_go_terms": tuple(sorted(matched_go_ids | matched_go_kw)),
                "matched_kegg_terms": tuple(sorted(matched_kegg_ids | matched_kegg_kw)),
                "evidence_directness": str(m.evidence_directness),
                "human_relevance_verified": m.human_relevance_verified,
                "study_overlap_flag": m.study_overlap_flag,
                "conflicting_evidence_note": m.conflicting_evidence_note,
            }
        )
    return results
