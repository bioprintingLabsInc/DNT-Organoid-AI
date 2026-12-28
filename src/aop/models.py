"""Data models for Milestone 2 Adverse Outcome Pathway (AOP) integration."""

from __future__ import annotations

from dataclasses import asdict, dataclass, field
from enum import StrEnum
from typing import Any


class OECDEndorsementStatus(StrEnum):
    """Official OECD AOP-Wiki endorsement classification."""

    WPHA_WNT_ENDORSED = "WPHA_WNT_ENDORSED"
    UNDER_DEVELOPMENT = "UNDER_DEVELOPMENT"
    PROPOSED = "PROPOSED"


class EvidenceDirectness(StrEnum):
    """Distinguishes direct mechanistic evidence from indirect or unsupported links."""

    DIRECT_EVIDENCE = "DIRECT_EVIDENCE"
    INDIRECT_ASSOCIATION = "INDIRECT_ASSOCIATION"
    UNSUPPORTED = "UNSUPPORTED"


class SpeciesContext(StrEnum):
    """Separates human-verified biological context from non-human evidence."""

    HUMAN = "HUMAN"
    HUMAN_AND_NON_HUMAN = "HUMAN_AND_NON_HUMAN"
    NON_HUMAN_MAMMALIAN = "NON_HUMAN_MAMMALIAN"
    NON_MAMMALIAN = "NON_MAMMALIAN"
    UNSPECIFIED = "UNSPECIFIED"


@dataclass(frozen=True, slots=True)
class AOPKeyEvent:
    """Single Molecular Initiating Event (MIE), Key Event (KE), or Adverse Outcome (AO)."""

    event_id: int
    event_type: str  # "MIE", "KE", or "AO"
    title: str
    biological_level: str
    dnt_process: str
    species_context: SpeciesContext
    evidence_strength: str
    source_url: str

    def to_dict(self) -> dict[str, Any]:
        d = asdict(self)
        d["species_context"] = str(self.species_context)
        return d


@dataclass(frozen=True, slots=True)
class AOPKeyEventRelationship:
    """Directed Key Event Relationship (KER) linking upstream to downstream Key Events."""

    ker_id: int
    aop_id: int
    upstream_event_id: int
    downstream_event_id: int
    adjacency: str
    weight_of_evidence: str
    quantitative_understanding: str
    source_url: str

    def to_dict(self) -> dict[str, Any]:
        return asdict(self)


@dataclass(frozen=True, slots=True)
class AOPRecord:
    """Curated, versioned Adverse Outcome Pathway record with provenance."""

    aop_id: int
    title: str
    short_name: str
    oecd_status: OECDEndorsementStatus
    mies: tuple[AOPKeyEvent, ...]
    key_events: tuple[AOPKeyEvent, ...]
    adverse_outcomes: tuple[AOPKeyEvent, ...]
    relationships: tuple[AOPKeyEventRelationship, ...]
    dnt_processes: tuple[str, ...]
    species_context: SpeciesContext
    evidence_strength: str
    source_name: str
    source_url: str
    database_version: str
    retrieval_date_utc: str
    raw_cache_sha256: str

    def to_dict(self) -> dict[str, Any]:
        return {
            "aop_id": self.aop_id,
            "title": self.title,
            "short_name": self.short_name,
            "oecd_status": str(self.oecd_status),
            "n_mies": len(self.mies),
            "n_key_events": len(self.key_events),
            "n_adverse_outcomes": len(self.adverse_outcomes),
            "n_relationships": len(self.relationships),
            "dnt_processes": "; ".join(self.dnt_processes),
            "species_context": str(self.species_context),
            "evidence_strength": self.evidence_strength,
            "source_name": self.source_name,
            "source_url": self.source_url,
            "database_version": self.database_version,
            "retrieval_date_utc": self.retrieval_date_utc,
            "raw_cache_sha256": self.raw_cache_sha256,
        }


@dataclass(frozen=True, slots=True)
class AOPGenePathwayMapping:
    """Evidence-based mapping linking a Key Event to standardized genes, GO BP, and KEGG pathways."""

    mapping_id: str
    aop_id: int
    event_id: int
    event_type: str
    event_title: str
    dnt_process: str
    gene_symbols: tuple[str, ...]
    go_bp_ids: tuple[str, ...]
    go_bp_keywords: tuple[str, ...]
    kegg_ids: tuple[str, ...]
    kegg_keywords: tuple[str, ...]
    evidence_directness: EvidenceDirectness
    species_context: SpeciesContext
    human_relevance_verified: bool
    evidence_source: str
    reference_url: str
    reference_pmid: str | None = None
    study_overlap_flag: bool = False
    conflicting_evidence_note: str = ""

    def to_dict(self) -> dict[str, Any]:
        return {
            "mapping_id": self.mapping_id,
            "aop_id": self.aop_id,
            "event_id": self.event_id,
            "event_type": self.event_type,
            "event_title": self.event_title,
            "dnt_process": self.dnt_process,
            "gene_symbols": "; ".join(self.gene_symbols),
            "go_bp_ids": "; ".join(self.go_bp_ids),
            "go_bp_keywords": "; ".join(self.go_bp_keywords),
            "kegg_ids": "; ".join(self.kegg_ids),
            "kegg_keywords": "; ".join(self.kegg_keywords),
            "evidence_directness": str(self.evidence_directness),
            "species_context": str(self.species_context),
            "human_relevance_verified": self.human_relevance_verified,
            "evidence_source": self.evidence_source,
            "reference_url": self.reference_url,
            "reference_pmid": self.reference_pmid or "",
            "study_overlap_flag": self.study_overlap_flag,
            "conflicting_evidence_note": self.conflicting_evidence_note,
        }


@dataclass(frozen=True, slots=True)
class KeyEventScore:
    """Contrast-level evidence-weighted transcriptomic perturbation score for one Key Event."""

    contrast_id: str
    dataset_id: str
    canon_key: str
    aop_id: int
    event_id: int
    event_type: str
    dnt_process: str
    evidence_weighted_score: float
    human_only_score: float
    direct_evidence_score: float
    indirect_evidence_score: float
    n_matched_degs: int
    n_matched_go_bp: int
    n_matched_kegg: int
    non_human_evidence_included: bool
    study_overlap_excluded: bool
    missing_or_conflicting_evidence: str
    interpretation_status: str = "PUTATIVE_TRANSCRIPTOMIC_PERTURBATION_NOT_EXPERIMENTAL_AOP_PROOF"

    def to_dict(self) -> dict[str, Any]:
        return asdict(self)
