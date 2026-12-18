"""RDKit structure standardization, physicochemical descriptors, and Morgan fingerprints."""

from __future__ import annotations

from typing import Any

import rdkit
from rdkit import Chem, DataStructs
from rdkit.Chem import Descriptors, Lipinski, rdFingerprintGenerator, rdMolDescriptors
from rdkit.Chem.MolStandardize import rdMolStandardize
from rdkit.Chem.Scaffolds import MurckoScaffold

from src.chemical_characterization.governance import can_compute_organic_descriptors
from src.chemical_characterization.models import (
    ChemicalCategory,
    ChemicalIdentityRecord,
    MolecularFingerprintRecord,
    PhysicochemicalDescriptorRecord,
)

MORGAN_RADIUS = 2
MORGAN_NBITS = 2048
MORGAN_INCLUDE_CHIRALITY = True


def _explicit_bit_vect(bits: list[int]) -> DataStructs.ExplicitBitVect:
    bv = DataStructs.ExplicitBitVect(len(bits))
    for idx, val in enumerate(bits):
        if val:
            bv.SetBit(idx)
    return bv


def tanimoto_similarity(bits_a: list[int], bits_b: list[int]) -> float:
    """Compute Tanimoto similarity between two binary fingerprint bit vectors."""
    if len(bits_a) != len(bits_b):
        raise ValueError(f"Fingerprint length mismatch: {len(bits_a)} != {len(bits_b)}")
    bv_a = _explicit_bit_vect(bits_a)
    bv_b = _explicit_bit_vect(bits_b)
    return float(DataStructs.TanimotoSimilarity(bv_a, bv_b))


def standardize_smiles_with_rdkit(smiles: str | None) -> dict[str, Any]:
    """Standardize SMILES using RDKit, separating tested form from salt-stripped parent."""
    if not smiles:
        return {"valid": False}
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        return {"valid": False}

    frags = Chem.GetMolFrags(mol, asMols=True, sanitizeFrags=True)
    has_multiple_frags = len(frags) > 1
    tested_canon = Chem.MolToSmiles(mol, isomericSmiles=False, canonical=True)
    tested_iso = Chem.MolToSmiles(mol, isomericSmiles=True, canonical=True)
    tested_inchi = Chem.MolToInchi(mol)
    tested_inchikey = Chem.MolToInchiKey(mol)
    tested_formula = rdMolDescriptors.CalcMolFormula(mol)

    chooser = rdMolStandardize.LargestFragmentChooser()
    uncharger = rdMolStandardize.Uncharger()
    parent_mol = uncharger.uncharge(chooser.choose(mol))
    parent_canon = Chem.MolToSmiles(parent_mol, isomericSmiles=False, canonical=True)
    parent_iso = Chem.MolToSmiles(parent_mol, isomericSmiles=True, canonical=True)
    parent_inchikey = Chem.MolToInchiKey(parent_mol)
    parent_conn = parent_inchikey.split("-")[0] if parent_inchikey else None

    try:
        scaffold_smiles = MurckoScaffold.MurckoScaffoldSmiles(mol=parent_mol)
    except Exception:
        scaffold_smiles = ""

    salt_parts: list[str] = []
    if has_multiple_frags:
        for frag in frags:
            f_uncharged = Chem.ToSmiles(uncharger.uncharge(frag), isomericSmiles=False, canonical=True) if hasattr(Chem, "ToSmiles") else Chem.MolToSmiles(uncharger.uncharge(frag), isomericSmiles=False, canonical=True)
            if f_uncharged != parent_canon:
                salt_parts.append(Chem.MolToSmiles(frag, isomericSmiles=False, canonical=True))

    chiral_centers = Chem.FindMolChiralCenters(parent_mol, includeUnassigned=True)
    has_unassigned_chiral = any(tag == "?" for _, tag in chiral_centers)
    has_defined_stereo = "@" in tested_iso or "/" in tested_iso or "\\" in tested_iso
    if has_unassigned_chiral:
        stereo_note = "unspecified_stereocenter_or_racemic"
    elif has_defined_stereo:
        stereo_note = "defined_stereochemistry"
    else:
        stereo_note = "achiral_no_stereocenters"

    return {
        "valid": True,
        "has_multiple_frags": has_multiple_frags,
        "tested_canonical_smiles": tested_canon,
        "tested_isomeric_smiles": tested_iso,
        "tested_inchi": tested_inchi,
        "tested_inchikey": tested_inchikey,
        "tested_formula": tested_formula,
        "parent_canonical_smiles": parent_canon,
        "parent_isomeric_smiles": parent_iso,
        "parent_inchikey": parent_inchikey,
        "parent_inchikey_connectivity": parent_conn,
        "murcko_scaffold_smiles": scaffold_smiles,
        "salt_or_counterion": "; ".join(salt_parts) if salt_parts else None,
        "stereoisomer_note": stereo_note,
        "rdkit_version": rdkit.__version__,
    }


def compute_descriptors_for_identity(
    identity: ChemicalIdentityRecord,
    pubchem_xlogp: float | None = None,
    pubchem_mw: float | None = None,
) -> PhysicochemicalDescriptorRecord:
    """Compute RDKit physicochemical descriptors on standardized parent structure when applicable."""
    applicable, reason = can_compute_organic_descriptors(identity.chemical_class)
    smiles_for_calc = identity.parent_isomeric_smiles or identity.parent_canonical_smiles or identity.canonical_smiles
    model_allowed = applicable and bool(smiles_for_calc) and identity.scientific_feature_eligibility == "ELIGIBLE"
    if not applicable or not smiles_for_calc:
        return PhysicochemicalDescriptorRecord(
            canonical_compound_id=identity.canonical_compound_id,
            original_name=identity.original_name,
            chemical_class=identity.chemical_class,
            feature_computed=False,
            identity_verification_status=identity.identity_verification_status,
            scientific_feature_eligibility=identity.scientific_feature_eligibility,
            model_input_allowed=False,
            quarantine_reason=identity.quarantine_reason,
            descriptors_applicable=False,
            applicability_reason=reason if not applicable else "Missing valid parent SMILES for descriptor calculation.",
            property_source="NOT_APPLICABLE" if not applicable else "MISSING",
            rdkit_version=rdkit.__version__,
            pubchem_xlogp=pubchem_xlogp,
            pubchem_mw=pubchem_mw,
        )

    mol = Chem.MolFromSmiles(smiles_for_calc)
    if mol is None:
        return PhysicochemicalDescriptorRecord(
            canonical_compound_id=identity.canonical_compound_id,
            original_name=identity.original_name,
            chemical_class=identity.chemical_class,
            feature_computed=False,
            identity_verification_status=identity.identity_verification_status,
            scientific_feature_eligibility=identity.scientific_feature_eligibility,
            model_input_allowed=False,
            quarantine_reason=identity.quarantine_reason,
            descriptors_applicable=False,
            applicability_reason="RDKit failed to parse parent SMILES.",
            property_source="MISSING",
            rdkit_version=rdkit.__version__,
            pubchem_xlogp=pubchem_xlogp,
            pubchem_mw=pubchem_mw,
        )

    return PhysicochemicalDescriptorRecord(
        canonical_compound_id=identity.canonical_compound_id,
        original_name=identity.original_name,
        chemical_class=identity.chemical_class,
        feature_computed=True,
        identity_verification_status=identity.identity_verification_status,
        scientific_feature_eligibility=identity.scientific_feature_eligibility,
        model_input_allowed=model_allowed,
        quarantine_reason=identity.quarantine_reason,
        descriptors_applicable=True,
        applicability_reason=reason,
        property_source="COMPUTATIONAL_RDKIT",
        rdkit_version=rdkit.__version__,
        molecular_weight=round(float(Descriptors.MolWt(mol)), 6),
        logp=round(float(Descriptors.MolLogP(mol)), 6),
        tpsa=round(float(Descriptors.TPSA(mol)), 6),
        hbd=int(Lipinski.NumHDonors(mol)),
        hba=int(Lipinski.NumHAcceptors(mol)),
        rotatable_bonds=int(Lipinski.NumRotatableBonds(mol)),
        formal_charge=int(Chem.GetFormalCharge(mol)),
        heavy_atom_count=int(mol.GetNumHeavyAtoms()),
        ring_count=int(Lipinski.RingCount(mol)),
        fraction_csp3=round(float(Lipinski.FractionCSP3(mol)), 6),
        pubchem_xlogp=pubchem_xlogp,
        pubchem_mw=pubchem_mw,
    )


def compute_morgan_fingerprint_for_identity(
    identity: ChemicalIdentityRecord,
    radius: int = MORGAN_RADIUS,
    nbits: int = MORGAN_NBITS,
    include_chirality: bool = MORGAN_INCLUDE_CHIRALITY,
) -> MolecularFingerprintRecord:
    """Compute RDKit Morgan fingerprint on parent isomeric/canonical SMILES when applicable."""
    applicable, reason = can_compute_organic_descriptors(identity.chemical_class)
    # Preserve stereochemistry on standardized parent (never fall back to non-isomeric canonical SMILES if isomeric is available)
    smiles_for_fp = (
        identity.parent_isomeric_smiles
        or identity.isomeric_smiles
        or identity.parent_canonical_smiles
        or identity.canonical_smiles
    )
    model_allowed = applicable and bool(smiles_for_fp) and identity.scientific_feature_eligibility == "ELIGIBLE"
    if not applicable or not smiles_for_fp:
        return MolecularFingerprintRecord(
            canonical_compound_id=identity.canonical_compound_id,
            original_name=identity.original_name,
            feature_computed=False,
            identity_verification_status=identity.identity_verification_status,
            scientific_feature_eligibility=identity.scientific_feature_eligibility,
            model_input_allowed=False,
            quarantine_reason=identity.quarantine_reason,
            fingerprint_applicable=False,
            applicability_reason=reason if not applicable else "Missing valid SMILES for fingerprint calculation.",
            radius=radius,
            nbits=nbits,
            include_chirality=include_chirality,
            rdkit_version=rdkit.__version__,
        )

    mol = Chem.MolFromSmiles(smiles_for_fp)
    if mol is None:
        return MolecularFingerprintRecord(
            canonical_compound_id=identity.canonical_compound_id,
            original_name=identity.original_name,
            feature_computed=False,
            identity_verification_status=identity.identity_verification_status,
            scientific_feature_eligibility=identity.scientific_feature_eligibility,
            model_input_allowed=False,
            quarantine_reason=identity.quarantine_reason,
            fingerprint_applicable=False,
            applicability_reason="RDKit failed to parse SMILES for fingerprint.",
            radius=radius,
            nbits=nbits,
            include_chirality=include_chirality,
            rdkit_version=rdkit.__version__,
        )

    gen = rdFingerprintGenerator.GetMorganGenerator(
        radius=radius,
        fpSize=nbits,
        includeChirality=include_chirality,
    )
    bv = gen.GetFingerprint(mol)
    bits = list(bv)
    return MolecularFingerprintRecord(
        canonical_compound_id=identity.canonical_compound_id,
        original_name=identity.original_name,
        feature_computed=True,
        identity_verification_status=identity.identity_verification_status,
        scientific_feature_eligibility=identity.scientific_feature_eligibility,
        model_input_allowed=model_allowed,
        quarantine_reason=identity.quarantine_reason,
        fingerprint_applicable=True,
        applicability_reason=reason,
        radius=radius,
        nbits=nbits,
        include_chirality=include_chirality,
        rdkit_version=rdkit.__version__,
        on_bits_count=int(sum(bits)),
        bit_vector=bits,
    )
