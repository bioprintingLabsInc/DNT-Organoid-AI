"""Data models for Stage 8E Chemical Identity and Molecular Characterization."""

from __future__ import annotations

from dataclasses import asdict, dataclass, field
from enum import Enum
from typing import Any


class ChemicalCategory(str, Enum):
    """Governance category governing descriptor and fingerprint applicability."""

    ORGANIC_SMALL_MOLECULE = "ORGANIC_SMALL_MOLECULE"
    SALT_OR_IONIC_ORGANIC = "SALT_OR_IONIC_ORGANIC"
    METAL_OR_INORGANIC = "METAL_OR_INORGANIC"
    ORGANOMETALLIC = "ORGANOMETALLIC"
    POLYMER_OR_MACROMOLECULE = "POLYMER_OR_MACROMOLECULE"
    PEPTIDE_OR_BIOLOGIC = "PEPTIDE_OR_BIOLOGIC"
    MIXTURE = "MIXTURE"
    UNRESOLVED_OR_AMBIGUOUS = "UNRESOLVED_OR_AMBIGUOUS"


class ResolutionStatus(str, Enum):
    """Identity resolution completeness status."""

    RESOLVED = "RESOLVED"
    PARTIALLY_RESOLVED = "PARTIALLY_RESOLVED"
    UNRESOLVED = "UNRESOLVED"


@dataclass
class ChemicalIdentityRecord:
    """Standardized chemical identity preserving tested form separately from parent."""

    canonical_compound_id: str
    original_name: str
    standardized_name: str | None
    synonyms: list[str] = field(default_factory=list)
    cas_rn: str | None = None
    pubchem_cid: int | None = None
    pubchem_candidate_cids_count: int = 0
    cas_roundtrip_verified: bool = False
    comptox_dtxsid: str | None = None
    dtxsid_source: str | None = None
    chembl_id: str | None = None
    canonical_smiles: str | None = None
    isomeric_smiles: str | None = None
    inchi: str | None = None
    inchikey: str | None = None
    parent_canonical_smiles: str | None = None
    parent_isomeric_smiles: str | None = None
    parent_inchikey: str | None = None
    parent_inchikey_connectivity: str | None = None
    murcko_scaffold_smiles: str | None = None
    molecular_formula: str | None = None
    chemical_class: str = ChemicalCategory.UNRESOLVED_OR_AMBIGUOUS.value
    tested_chemical_form: str = ""
    geo_tested_form_verification: str = "NAME_ONLY_FROM_GEO"
    database_identity_verification: str = "UNVERIFIED"
    experimental_form_verification: str = "NAME_ONLY_FROM_GEO_UNVERIFIED_EXPERIMENTAL_FORM"
    identity_verification_status: str = "UNVERIFIED"
    scientific_feature_eligibility: str = "NOT_APPLICABLE"
    quarantine_reason: str | None = None
    parent_compound: str | None = None
    salt_or_counterion: str | None = None
    stereoisomer_note: str | None = None
    resolution_status: str = ResolutionStatus.UNRESOLVED.value
    resolution_sources: list[str] = field(default_factory=list)
    resolution_notes: str = ""
    is_duplicate_of: str | None = None

    def to_dict(self) -> dict[str, Any]:
        d = asdict(self)
        d["synonyms"] = "; ".join(self.synonyms[:25])
        d["resolution_sources"] = "; ".join(self.resolution_sources)
        return d


@dataclass
class PhysicochemicalDescriptorRecord:
    """Physicochemical descriptors with explicit computational vs experimental provenance."""

    canonical_compound_id: str
    original_name: str
    chemical_class: str
    feature_computed: bool
    identity_verification_status: str
    scientific_feature_eligibility: str
    model_input_allowed: bool
    quarantine_reason: str | None
    descriptors_applicable: bool
    applicability_reason: str
    property_source: str  # COMPUTATIONAL_RDKIT | NOT_APPLICABLE | MISSING
    rdkit_version: str | None = None
    molecular_weight: float | None = None
    logp: float | None = None
    tpsa: float | None = None
    hbd: int | None = None
    hba: int | None = None
    rotatable_bonds: int | None = None
    formal_charge: int | None = None
    heavy_atom_count: int | None = None
    ring_count: int | None = None
    fraction_csp3: float | None = None
    pubchem_xlogp: float | None = None
    pubchem_mw: float | None = None

    def to_dict(self) -> dict[str, Any]:
        return asdict(self)


@dataclass
class MolecularFingerprintRecord:
    """RDKit Morgan fingerprint record with full parameterization metadata."""

    canonical_compound_id: str
    original_name: str
    feature_computed: bool
    identity_verification_status: str
    scientific_feature_eligibility: str
    model_input_allowed: bool
    quarantine_reason: str | None
    fingerprint_applicable: bool
    applicability_reason: str
    radius: int = 2
    nbits: int = 2048
    include_chirality: bool = True
    rdkit_version: str = ""
    on_bits_count: int | None = None
    bit_vector: list[int] | None = None


@dataclass
class TargetMechanismRecord:
    """Authoritative target and mechanism-of-action evidence record."""

    canonical_compound_id: str
    original_name: str
    target_name: str | None
    target_chembl_id: str | None
    mechanism_of_action: str | None
    interaction_type: str | None
    supporting_evidence: str
    evidence_source: str
    confidence: str
    scientific_feature_eligibility: str
    model_input_allowed: bool
    quarantine_reason: str | None
    literature_references: str
    database_identifiers: str

    def to_dict(self) -> dict[str, Any]:
        return asdict(self)


@dataclass
class Stage8EResult:
    """Summary result returned by Stage 8E execution."""

    total_chemicals: int
    resolved_count: int
    partially_resolved_count: int
    unresolved_count: int
    valid_descriptors_count: int
    valid_fingerprints_count: int
    supported_targets_count: int
    output_dir: str
    provenance_manifest_path: str
    artifacts: dict[str, str] = field(default_factory=dict)
