"""Stage 8B: AI/ML Partitioning and Data Leakage Safeguards.

Enforces strict separation between:
1. UNRESTRICTED_REFERENCE: Fixed external biological interactomes independent of empirical cohorts.
2. DESCRIPTIVE_EXPLORATION: Observational response summaries not directly used for ML evaluation.
3. TRAINING_ONLY: Empirical data-adaptive networks fitted strictly within training partitions.
4. HELD_OUT_EVALUATION: Validation and test chemicals prohibited from entering network fitting.
"""

from typing import Any

from src.features.coresponse.models import (
    BiologicalNetwork,
    CoresponseQCStatus,
    GeneNetworkEdge,
    NetworkRelationshipType,
    PartitionAssignment,
)
from src.features.cross_study.models import (
    ConditionGeneResponseRecord,
    ConditionGeneResponseRegistry,
)


FORBIDDEN_LEAKAGE_TERMS = {
    "dnt_positive",
    "dnt_negative",
    "regulatory_positive",
    "regulatory_negative",
    "gold_standard_positive",
    "gold_standard_negative",
    "neurotoxic_label",
    "non_neurotoxic_label",
    "training_class",
    "test_class",
}


LEGACY_QUARANTINED_CORESPONSE_STUDIES: dict[str, str] = {
    "GSE232218": (
        "GSE232218 legacy Stage 8B network generated 2026-11-29 from unnormalized counts pooled across 4 heterogeneous "
        "conditions prior to the homogeneous-condition guard; excluded from predictive features until reassessed."
    ),
}


def _split_chemical_tokens(value: str) -> set[str]:
    """Split single or mixture chemical identifiers/names into normalized tokens."""
    tokens: set[str] = set()
    raw = str(value or "").strip()
    if not raw:
        return tokens
    tokens.add(raw.upper())
    for part in raw.replace("+", ";").replace("|", ";").split(";"):
        p = part.strip().upper()
        if p:
            tokens.add(p)
    return tokens


def is_network_eligible_for_predictive_features(network: BiologicalNetwork) -> tuple[bool, str | None]:
    """Return (True, None) if network is cleared for predictive ML features, else (False, reason)."""
    prov = getattr(network, "provenance", {}) or {}
    candidates = {
        str(getattr(network, "study_id", "") or "").strip().upper(),
        str(prov.get("study_id") or "").strip().upper(),
        str(prov.get("study_family_id") or "").strip().upper(),
    }
    for edge in getattr(network, "edges", ()):
        for sc in getattr(edge, "study_context", ()):
            candidates.add(str(sc).strip().upper())
    for q_id, reason in LEGACY_QUARANTINED_CORESPONSE_STUDIES.items():
        if q_id in candidates or q_id in str(getattr(network, "network_id", "")).upper():
            return False, reason
    return True, None


def filter_registry_by_training_partition(
    registry: ConditionGeneResponseRegistry,
    training_chemical_ids: set[str],
    training_study_family_ids: set[str] | None = None,
    held_out_chemical_ids: set[str] | None = None,
    held_out_study_family_ids: set[str] | None = None,
) -> ConditionGeneResponseRegistry:
    """Filter registry to include ONLY records from approved training chemicals and study families.

    Excludes mixture records containing any held-out chemical, held-out study families,
    and legacy quarantined GSE232218 predictive network inputs.
    """
    clean_chem_ids = {t for c in training_chemical_ids for t in _split_chemical_tokens(c)}
    clean_held_chems = {t for c in (held_out_chemical_ids or set()) for t in _split_chemical_tokens(c)}
    clean_fam_ids = {f.strip().upper() for f in training_study_family_ids} if training_study_family_ids else None
    clean_held_fams = {f.strip().upper() for f in (held_out_study_family_ids or set())}

    filtered_records: list[ConditionGeneResponseRecord] = []
    for r in registry.records:
        rec_tokens = _split_chemical_tokens(r.compound_id) | _split_chemical_tokens(r.compound_name)
        if clean_held_chems and (rec_tokens & clean_held_chems):
            continue
        if clean_chem_ids and not (rec_tokens & clean_chem_ids):
            continue
        fam_u = str(r.study_family_id or "").strip().upper()
        if clean_held_fams and fam_u in clean_held_fams:
            continue
        if clean_fam_ids and fam_u not in clean_fam_ids:
            continue
        filtered_records.append(r)

    return ConditionGeneResponseRegistry(
        registry_id=f"{registry.registry_id}_training_partition",
        records=tuple(filtered_records),
        registry_version=registry.registry_version,
    )


def verify_partition_isolation(
    network: BiologicalNetwork,
    held_out_chemicals: set[str],
    held_out_study_families: set[str] | None = None,
) -> tuple[bool, list[str]]:
    """Audit network to verify zero contamination from held-out chemicals, mixtures, study families, or quarantined studies.

    Returns:
        tuple of (is_isolated: bool, violations: list[str])
    """
    violations: list[str] = []
    clean_held_out = {t for c in held_out_chemicals for t in _split_chemical_tokens(c)}
    clean_held_fams = {f.strip().upper() for f in (held_out_study_families or set()) if f.strip()}

    if network.relationship_type == NetworkRelationshipType.DATA_ADAPTIVE_PREDICTION_FEATURE:
        elig_ok, elig_reason = is_network_eligible_for_predictive_features(network)
        if not elig_ok:
            violations.append(f"Network {network.network_id}: {elig_reason}")

        prov = getattr(network, "provenance", {}) or {}
        net_studies = {
            str(getattr(network, "study_id", "") or "").strip().upper(),
            str(prov.get("study_id") or "").strip().upper(),
            str(prov.get("study_family_id") or "").strip().upper(),
        }
        if clean_held_fams and (net_studies & clean_held_fams):
            violations.append(
                f"Network {network.network_id}: Held-out study family leaked into prediction network!"
            )

        for edge in network.edges:
            for chem in edge.compound_context:
                if _split_chemical_tokens(chem) & clean_held_out:
                    violations.append(
                        f"Edge {edge.edge_id}: Held-out evaluation chemical '{chem}' "
                        f"leaked into training-fitted prediction network!"
                    )
            if clean_held_fams:
                edge_studies = {str(sc).strip().upper() for sc in getattr(edge, "study_context", ())}
                if edge_studies & clean_held_fams:
                    violations.append(
                        f"Edge {edge.edge_id}: Held-out study family in study_context '{edge.study_context}'!"
                    )
                notes_u = str(edge.provenance_notes or "").upper()
                for fam in clean_held_fams:
                    if fam in notes_u:
                        violations.append(
                            f"Edge {edge.edge_id}: Held-out study family '{fam}' referenced in prediction network!"
                        )

    # Check for forbidden supervisory outcome leakage
    for edge in network.edges:
        corpus = f"{edge.scientific_limitations} {edge.provenance_notes or ''}".lower()
        for term in FORBIDDEN_LEAKAGE_TERMS:
            if term in corpus:
                violations.append(
                    f"Edge {edge.edge_id}: Detected forbidden DNT supervisory term '{term}'."
                )

    is_isolated = (len(violations) == 0)
    return is_isolated, violations
