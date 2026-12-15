"""Unit, scientific governance, and integration tests for Stage 8E."""

from __future__ import annotations

import json
from pathlib import Path

import pandas as pd
import pytest

from src.chemical_characterization.descriptors import (
    compute_descriptors_for_identity,
    compute_morgan_fingerprint_for_identity,
    standardize_smiles_with_rdkit,
    tanimoto_similarity,
)
from src.chemical_characterization.governance import (
    assert_no_label_leakage,
    can_compute_organic_descriptors,
    canonicalize_compound_key,
    convert_concentration_to_um,
    load_diagnostic_chemical_features_unfiltered,
    load_governed_chemical_features,
    validate_cas_check_digit,
)
from src.chemical_characterization.models import ChemicalCategory, ChemicalIdentityRecord
from src.chemical_characterization.pipeline import run_stage8e


STAGE8E_OUT = Path("docs/results/stage8e")


def test_cas_check_digit_validation() -> None:
    assert validate_cas_check_digit("99-66-1") is True  # Valproic acid
    assert validate_cas_check_digit("80-05-7") is True  # Bisphenol A
    assert validate_cas_check_digit("99-66-9") is False
    assert validate_cas_check_digit("not-a-cas") is False


def test_descriptor_and_fingerprint_reproducibility_and_tanimoto() -> None:
    ident_dep = ChemicalIdentityRecord(
        canonical_compound_id="diethyl_phthalate",
        original_name="Diethyl phthalate",
        standardized_name="Diethyl phthalate",
        canonical_smiles="CCOC(=O)c1ccccc1C(=O)OCC",
        isomeric_smiles="CCOC(=O)c1ccccc1C(=O)OCC",
        parent_canonical_smiles="CCOC(=O)c1ccccc1C(=O)OCC",
        chemical_class=ChemicalCategory.ORGANIC_SMALL_MOLECULE.value,
    )
    ident_dprp = ChemicalIdentityRecord(
        canonical_compound_id="dipropyl_phthalate",
        original_name="Dipropyl phthalate",
        standardized_name="Dipropyl phthalate",
        canonical_smiles="CCCOC(=O)c1ccccc1C(=O)OCCC",
        isomeric_smiles="CCCOC(=O)c1ccccc1C(=O)OCCC",
        parent_canonical_smiles="CCCOC(=O)c1ccccc1C(=O)OCCC",
        chemical_class=ChemicalCategory.ORGANIC_SMALL_MOLECULE.value,
    )
    ident_vpa = ChemicalIdentityRecord(
        canonical_compound_id="valproic_acid",
        original_name="Valproic acid",
        standardized_name="Valproic acid",
        canonical_smiles="CCCC(CCC)C(=O)O",
        isomeric_smiles="CCCC(CCC)C(=O)O",
        parent_canonical_smiles="CCCC(CCC)C(=O)O",
        chemical_class=ChemicalCategory.ORGANIC_SMALL_MOLECULE.value,
    )

    d1 = compute_descriptors_for_identity(ident_dep)
    d2 = compute_descriptors_for_identity(ident_dep)
    assert d1 == d2
    assert d1.descriptors_applicable is True
    assert d1.property_source == "COMPUTATIONAL_RDKIT"
    assert d1.heavy_atom_count == 16

    fp_dep_1 = compute_morgan_fingerprint_for_identity(ident_dep)
    fp_dep_2 = compute_morgan_fingerprint_for_identity(ident_dep)
    fp_dprp = compute_morgan_fingerprint_for_identity(ident_dprp)
    fp_vpa = compute_morgan_fingerprint_for_identity(ident_vpa)

    assert fp_dep_1.bit_vector == fp_dep_2.bit_vector
    assert fp_dep_1.nbits == 2048
    assert fp_dep_1.radius == 2
    assert fp_dep_1.include_chirality is True

    sim_self = tanimoto_similarity(fp_dep_1.bit_vector, fp_dep_2.bit_vector)
    sim_analog = tanimoto_similarity(fp_dep_1.bit_vector, fp_dprp.bit_vector)
    sim_unrelated = tanimoto_similarity(fp_dep_1.bit_vector, fp_vpa.bit_vector)
    assert sim_self == pytest.approx(1.0)
    assert sim_analog > sim_unrelated


def test_salt_and_stereoisomer_separation() -> None:
    # Sodium valproate salt vs parent valproic acid
    std = standardize_smiles_with_rdkit("CCCC(CCC)C(=O)[O-].[Na+]")
    assert std["valid"] is True
    assert std["has_multiple_frags"] is True
    assert std["parent_canonical_smiles"] == "CCCC(CCC)C(=O)O"
    assert "[Na+]" in (std["salt_or_counterion"] or "")

    # Chiral salt stereochemistry preservation (L-glutamate vs D-glutamate)
    l_salt = standardize_smiles_with_rdkit("C(CC(=O)O)[C@@H](C(=O)[O-])N.[Na+]")
    d_salt = standardize_smiles_with_rdkit("C(CC(=O)O)[C@H](C(=O)[O-])N.[Na+]")
    assert "@" in (l_salt["parent_isomeric_smiles"] or "")
    assert l_salt["parent_isomeric_smiles"] != d_salt["parent_isomeric_smiles"]
    fp_l = compute_morgan_fingerprint_for_identity(
        ChemicalIdentityRecord(
            canonical_compound_id="l_glu",
            original_name="L-MSG",
            standardized_name="L-MSG",
            parent_canonical_smiles=l_salt["parent_canonical_smiles"],
            parent_isomeric_smiles=l_salt["parent_isomeric_smiles"],
            chemical_class=ChemicalCategory.SALT_OR_IONIC_ORGANIC.value,
            scientific_feature_eligibility="ELIGIBLE",
        )
    )
    fp_d = compute_morgan_fingerprint_for_identity(
        ChemicalIdentityRecord(
            canonical_compound_id="d_glu",
            original_name="D-MSG",
            standardized_name="D-MSG",
            parent_canonical_smiles=d_salt["parent_canonical_smiles"],
            parent_isomeric_smiles=d_salt["parent_isomeric_smiles"],
            chemical_class=ChemicalCategory.SALT_OR_IONIC_ORGANIC.value,
            scientific_feature_eligibility="ELIGIBLE",
        )
    )
    assert fp_l.bit_vector != fp_d.bit_vector

    # Stereoisomer note
    iso = standardize_smiles_with_rdkit("C([C@@H]([C@@H]1C(=C(C(=O)O1)O)O)O)O")
    assert iso["valid"] is True
    assert iso["stereoisomer_note"] == "defined_stereochemistry"


def test_metals_polymers_biologics_and_ambiguous_blocked() -> None:
    for cat in (
        ChemicalCategory.METAL_OR_INORGANIC,
        ChemicalCategory.ORGANOMETALLIC,
        ChemicalCategory.POLYMER_OR_MACROMOLECULE,
        ChemicalCategory.PEPTIDE_OR_BIOLOGIC,
        ChemicalCategory.MIXTURE,
        ChemicalCategory.UNRESOLVED_OR_AMBIGUOUS,
    ):
        ok, _ = can_compute_organic_descriptors(cat)
        assert ok is False


def test_concentration_conversion_governance() -> None:
    # Blocked when tested form is unverified
    val, status = convert_concentration_to_um(10.0, "ug/mL", mw_tested_form=144.21, tested_form_verified=False)
    assert val is None
    assert status == "blocked_unverified_tested_form_or_mw"

    # Allowed when tested form and MW are verified
    val_ok, status_ok = convert_concentration_to_um(144.21, "ug/mL", mw_tested_form=144.21, tested_form_verified=True)
    assert val_ok == pytest.approx(1000.0)
    assert status_ok == "converted_via_verified_tested_form_mw"


def test_no_label_leakage_guard() -> None:
    assert_no_label_leakage(["canonical_compound_id", "molecular_weight", "logp"], context="test")
    with pytest.raises(ValueError, match="DNT label leakage detected"):
        assert_no_label_leakage(["canonical_compound_id", "dnt_label"], context="test")


def test_unseen_chemical_and_api_failure_graceful_fallback(tmp_path: Path) -> None:
    res = run_stage8e(
        chemicals=["Valproic acid", "UNSEEN_NONEXISTENT_CHEMICAL_XYZ_999"],
        output_dir=tmp_path / "stage8e_unseen",
        cache_dir=Path("data/cache/stage8e"),
        offline_only=True,
    )
    assert res.total_chemicals == 2
    assert res.valid_descriptors_count == 1
    assert res.unresolved_count == 1


def test_duplicate_detection_via_parent_inchikey(tmp_path: Path) -> None:
    res = run_stage8e(
        chemicals=["Valproic acid", "2-Propylpentanoic acid"],
        output_dir=tmp_path / "stage8e_dup",
        cache_dir=tmp_path / "cache_dup",
        offline_only=False,
    )
    id_df = pd.read_csv(res.artifacts["identity_csv"])
    dups = id_df[id_df["is_duplicate_of"].notna()]
    assert len(dups) == 1


def test_generated_stage8e_deliverables_and_contrast_mapping() -> None:
    assert (STAGE8E_OUT / "chemical_identity_registry.csv").exists()
    assert (STAGE8E_OUT / "molecular_descriptor_matrix.csv").exists()
    assert (STAGE8E_OUT / "molecular_fingerprint_matrix.csv").exists()
    assert (STAGE8E_OUT / "chemical_target_mechanism_registry.csv").exists()
    assert (STAGE8E_OUT / "compound_to_experimental_contrast_mapping.csv").exists()

    cov = json.loads((STAGE8E_OUT / "chemical_feature_coverage_report.json").read_text(encoding="utf-8"))
    assert cov["total_candidate_chemicals"] == 119
    assert cov["resolved_identities"] == 103
    assert cov["partially_resolved_identities"] == 13
    assert cov["unresolved_identities"] == 3
    assert cov["valid_molecular_descriptors"] == 105
    assert cov["eligible_molecular_descriptors_unquarantined"] == 102
    assert cov["valid_molecular_fingerprints"] == 105
    assert cov["eligible_molecular_fingerprints_unquarantined"] == 102
    assert cov["quarantined_ambiguous_chemicals"] == 8
    assert cov["contrast_mapping_summary"]["total_register_contrasts"] == 271
    assert cov["contrast_mapping_summary"]["active_accepted_contrasts"] == 249
    assert cov["contrast_mapping_summary"]["active_contrasts_with_computed_chemical_features"] == 223
    assert cov["contrast_mapping_summary"]["active_contrasts_with_chemical_descriptors"] == 220
    assert cov["contrast_mapping_summary"]["active_contrasts_transcriptomics_only_fallback"] == 29

    id_df = pd.read_csv(STAGE8E_OUT / "chemical_identity_registry.csv")
    assert int(id_df["cas_roundtrip_verified"].sum()) == 116
    assert (id_df["database_identity_verification"] == "PUBCHEM_CAS_ROUNDTRIP_VERIFIED").sum() == 116
    assert (id_df["experimental_form_verification"] == "NAME_ONLY_FROM_GEO_STEREO_UNSPECIFIED_OR_RACEMIC").sum() == 14
    bha_row = id_df[id_df["original_name"] == "Butylated hydroxyanisole (BHA)"].iloc[0]
    assert bha_row["database_identity_verification"] == "PUBCHEM_CAS_ROUNDTRIP_VERIFIED"
    assert bha_row["experimental_form_verification"] == "ISOMER_MIXTURE_AMBIGUITY_IN_GEO"
    assert bha_row["geo_tested_form_verification"] == "ISOMER_MIXTURE_AMBIGUITY_IN_GEO"
    assert bha_row["resolution_status"] == "PARTIALLY_RESOLVED"
    assert bha_row["scientific_feature_eligibility"] == "QUARANTINED_AMBIGUOUS_IDENTITY"
    assert bha_row["dtxsid_source"] == "PUBCHEM_REGISTRYID_XREF"

    msg_row = id_df[id_df["original_name"] == "Monosodium glutamate"].iloc[0]
    assert msg_row["salt_or_counterion"] == "O; [Na+]"
    assert "@" in str(msg_row["parent_isomeric_smiles"])

    prov = json.loads((STAGE8E_OUT / "stage8e_data_provenance_manifest.json").read_text(encoding="utf-8"))
    assert prov["databases_queried"]["CTD"].startswith("NOT_IMPLEMENTED")
    assert prov["databases_queried"]["EPA_CompTox_DTXSID"].startswith("PUBCHEM_REGISTRYID_XREF_ONLY")

    desc_df = pd.read_csv(STAGE8E_OUT / "molecular_descriptor_matrix.csv")
    fp_df = pd.read_csv(STAGE8E_OUT / "molecular_fingerprint_matrix.csv")
    assert_no_label_leakage(desc_df.columns, "generated_descriptor_matrix")
    assert_no_label_leakage(fp_df.columns, "generated_fingerprint_matrix")

    map_df = pd.read_csv(STAGE8E_OUT / "compound_to_experimental_contrast_mapping.csv")
    assert "final_training_eligibility_status" in map_df.columns
    assert set(map_df[map_df["transcriptomics_register_accepted"]]["final_training_eligibility_status"]) == {
        "PENDING_INDEPENDENT_REVIEW"
    }
    # Case-insensitive normalization bridges Valproic Acid & L-ascorbic acid (Vitamin C)
    vpa_rows = map_df[map_df["canonical_compound_id"] == canonicalize_compound_key("Valproic Acid")]
    assert not vpa_rows.empty
    assert bool(vpa_rows["matched_stage8e_chemical"].all()) is True
    assert bool(vpa_rows["chemical_descriptors_available"].all()) is True


def test_quarantine_and_leakage_negative_guards(tmp_path: Path) -> None:
    """Negative tests: quarantined chemicals and DNT labels cannot enter production model inputs."""
    # Production loader must not allow bypassing quarantine filtering
    with pytest.raises(TypeError):
        load_governed_chemical_features(STAGE8E_OUT / "molecular_descriptor_matrix.csv", exclude_quarantined=False)  # type: ignore[call-arg]

    gov_desc = load_governed_chemical_features(STAGE8E_OUT / "molecular_descriptor_matrix.csv")
    assert len(gov_desc) == 102
    quarantined_names = {"Butylated hydroxyanisole (BHA)", "Dioxin", "Kainate", "Arsenic", "DG"}
    assert set(gov_desc["original_name"]).isdisjoint(quarantined_names)

    # Diagnostic loader is separate and retains all 119 rows for auditing while still blocking DNT label leakage
    diag_desc = load_diagnostic_chemical_features_unfiltered(STAGE8E_OUT / "molecular_descriptor_matrix.csv")
    assert len(diag_desc) == 119
    assert not set(diag_desc["original_name"]).isdisjoint(quarantined_names)

    gov_fp = load_governed_chemical_features(STAGE8E_OUT / "molecular_fingerprint_matrix.csv")
    assert len(gov_fp) == 102
    assert set(gov_fp["original_name"]).isdisjoint(quarantined_names)

    gov_tgt = load_governed_chemical_features(STAGE8E_OUT / "chemical_target_mechanism_registry.csv")
    assert set(gov_tgt["original_name"]).isdisjoint(quarantined_names)

    # Injecting a DNT label column must raise ValueError
    leaked_csv = tmp_path / "leaked_features.csv"
    gov_desc.assign(dnt_label="POSITIVE").to_csv(leaked_csv, index=False)
    with pytest.raises(ValueError, match="DNT label leakage detected"):
        load_governed_chemical_features(leaked_csv)

    # Removing governance columns must raise ValueError
    ungoverned_csv = tmp_path / "ungoverned_features.csv"
    gov_desc.drop(columns=["model_input_allowed"]).to_csv(ungoverned_csv, index=False)
    with pytest.raises(ValueError, match="Governance columns missing"):
        load_governed_chemical_features(ungoverned_csv)
