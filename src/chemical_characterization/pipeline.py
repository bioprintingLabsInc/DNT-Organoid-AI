"""Stage 8E pipeline: Chemical Identity, Descriptors, Fingerprints, Targets, and Contrast Mapping."""

from __future__ import annotations

import argparse
import csv
import json
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

import pandas as pd
import rdkit

from src.chemical_characterization.descriptors import (
    MORGAN_INCLUDE_CHIRALITY,
    MORGAN_NBITS,
    MORGAN_RADIUS,
    compute_descriptors_for_identity,
    compute_morgan_fingerprint_for_identity,
)
from src.chemical_characterization.governance import (
    assert_no_label_leakage,
    canonicalize_compound_key,
)
from src.chemical_characterization.models import (
    ChemicalIdentityRecord,
    MolecularFingerprintRecord,
    PhysicochemicalDescriptorRecord,
    ResolutionStatus,
    Stage8EResult,
    TargetMechanismRecord,
)
from src.chemical_characterization.resolvers import (
    CachedChemicalClient,
    resolve_chemical_identity,
)

REPO_ROOT = Path(__file__).resolve().parents[2]
DEFAULT_V21_MANIFEST = REPO_ROOT / "data/manifests/v21_filtered_execution_manifest.json"
DEFAULT_REGISTER = REPO_ROOT / "docs/results/scientific_audit/FINAL_271_COMPARISON_ACCEPTANCE_REGISTER.csv"
DEFAULT_OUT_DIR = REPO_ROOT / "docs/results/stage8e"
DEFAULT_CACHE_DIR = REPO_ROOT / "data/cache/stage8e"


def load_v21_candidate_chemicals(manifest_path: Path = DEFAULT_V21_MANIFEST) -> list[str]:
    """Load the 119 unique candidate chemicals from the v21 filtered execution manifest."""
    data = json.loads(Path(manifest_path).read_text(encoding="utf-8"))
    chems: set[str] = set()
    for comp in data.get("inferential_eligible_comparisons", []):
        for ch in comp.get("chemicals", []):
            s = str(ch).strip()
            if s:
                chems.add(s)
    return sorted(chems)


def run_stage8e(
    chemicals: list[str] | None = None,
    output_dir: Path = DEFAULT_OUT_DIR,
    cache_dir: Path = DEFAULT_CACHE_DIR,
    register_path: Path = DEFAULT_REGISTER,
    offline_only: bool = False,
) -> Stage8EResult:
    """Execute Stage 8E chemical characterization and emit all governed deliverables."""
    out_dir = Path(output_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    target_chemicals = chemicals if chemicals is not None else load_v21_candidate_chemicals()

    client = CachedChemicalClient(cache_dir=Path(cache_dir), offline_only=offline_only)

    identities: list[ChemicalIdentityRecord] = []
    descriptors: list[PhysicochemicalDescriptorRecord] = []
    fingerprints: list[MolecularFingerprintRecord] = []
    targets: list[TargetMechanismRecord] = []
    audit_rows: list[dict[str, Any]] = []
    missing_rows: list[dict[str, Any]] = []

    seen_parent_ik: dict[str, str] = {}
    seen_cid_keys: dict[str, ChemicalIdentityRecord] = {}

    for idx, cname in enumerate(target_chemicals, start=1):
        print(f"[Stage 8E] ({idx}/{len(target_chemicals)}) Resolving {cname}...", flush=True)
        ident, extra, t_recs = resolve_chemical_identity(cname, client)

        # Duplicate detection by parent InChIKey or canonical_compound_id
        if ident.parent_inchikey and ident.parent_inchikey in seen_parent_ik:
            ident.is_duplicate_of = seen_parent_ik[ident.parent_inchikey]
        elif ident.parent_inchikey:
            seen_parent_ik[ident.parent_inchikey] = ident.original_name

        desc = compute_descriptors_for_identity(
            ident,
            pubchem_xlogp=extra.get("pubchem_xlogp"),
            pubchem_mw=extra.get("pubchem_mw"),
        )
        fp = compute_morgan_fingerprint_for_identity(ident)

        identities.append(ident)
        seen_cid_keys[ident.canonical_compound_id] = ident
        descriptors.append(desc)
        fingerprints.append(fp)
        targets.extend(t_recs)

        audit_rows.append(
            {
                "canonical_compound_id": ident.canonical_compound_id,
                "original_name": ident.original_name,
                "standardized_name": ident.standardized_name,
                "chemical_class": ident.chemical_class,
                "resolution_status": ident.resolution_status,
                "has_pubchem_cid": ident.pubchem_cid is not None,
                "pubchem_candidate_cids_count": ident.pubchem_candidate_cids_count,
                "has_cas_rn": ident.cas_rn is not None,
                "cas_roundtrip_verified": ident.cas_roundtrip_verified,
                "has_dtxsid": ident.comptox_dtxsid is not None,
                "dtxsid_source": ident.dtxsid_source,
                "geo_tested_form_verification": ident.geo_tested_form_verification,
                "database_identity_verification": ident.database_identity_verification,
                "experimental_form_verification": ident.experimental_form_verification,
                "identity_verification_status": ident.identity_verification_status,
                "scientific_feature_eligibility": ident.scientific_feature_eligibility,
                "quarantine_reason": ident.quarantine_reason,
                "has_chembl_id": ident.chembl_id is not None,
                "has_smiles": ident.canonical_smiles is not None,
                "has_inchikey": ident.inchikey is not None,
                "descriptors_applicable": desc.descriptors_applicable,
                "fingerprint_applicable": fp.fingerprint_applicable,
                "n_targets_found": len(t_recs),
                "is_duplicate_of": ident.is_duplicate_of,
                "api_errors": "; ".join(extra.get("errors", [])),
                "resolution_notes": ident.resolution_notes,
            }
        )

        if not desc.descriptors_applicable or ident.resolution_status != ResolutionStatus.RESOLVED.value:
            missing_fields = [
                f
                for f, ok in [
                    ("pubchem_cid", ident.pubchem_cid is not None),
                    ("cas_rn", ident.cas_rn is not None),
                    ("comptox_dtxsid", ident.comptox_dtxsid is not None),
                    ("chembl_id", ident.chembl_id is not None),
                    ("smiles", ident.canonical_smiles is not None),
                    ("descriptors", desc.descriptors_applicable),
                    ("morgan_fingerprint", fp.fingerprint_applicable),
                ]
                if not ok
            ]
            missing_rows.append(
                {
                    "canonical_compound_id": ident.canonical_compound_id,
                    "original_name": ident.original_name,
                    "chemical_class": ident.chemical_class,
                    "resolution_status": ident.resolution_status,
                    "missing_or_unsupported": "; ".join(missing_fields),
                    "reason": desc.applicability_reason if not desc.descriptors_applicable else ident.resolution_notes,
                }
            )

    # 1. Chemical identity registry (CSV + JSON)
    id_df = pd.DataFrame([r.to_dict() for r in identities])
    assert_no_label_leakage(id_df.columns, "chemical_identity_registry")
    id_csv = out_dir / "chemical_identity_registry.csv"
    id_json = out_dir / "chemical_identity_registry.json"
    id_df.to_csv(id_csv, index=False)
    id_json.write_text(json.dumps([r.to_dict() for r in identities], indent=2), encoding="utf-8")

    # 2. Molecular descriptor matrix (CSV)
    desc_df = pd.DataFrame([d.to_dict() for d in descriptors])
    assert_no_label_leakage(desc_df.columns, "molecular_descriptor_matrix")
    desc_csv = out_dir / "molecular_descriptor_matrix.csv"
    desc_df.to_csv(desc_csv, index=False)

    # 3. Molecular fingerprint matrix (CSV)
    fp_cols = [f"morgan_r{MORGAN_RADIUS}_b{i}" for i in range(MORGAN_NBITS)]
    fp_records: list[dict[str, Any]] = []
    for fp in fingerprints:
        row: dict[str, Any] = {
            "canonical_compound_id": fp.canonical_compound_id,
            "original_name": fp.original_name,
            "feature_computed": fp.feature_computed,
            "identity_verification_status": fp.identity_verification_status,
            "scientific_feature_eligibility": fp.scientific_feature_eligibility,
            "model_input_allowed": fp.model_input_allowed,
            "quarantine_reason": fp.quarantine_reason,
            "fingerprint_applicable": fp.fingerprint_applicable,
            "on_bits_count": fp.on_bits_count,
        }
        bits = fp.bit_vector if fp.bit_vector is not None else [None] * MORGAN_NBITS
        for col, val in zip(fp_cols, bits):
            row[col] = val
        fp_records.append(row)
    fp_df = pd.DataFrame(fp_records)
    assert_no_label_leakage(fp_df.columns, "molecular_fingerprint_matrix")
    fp_csv = out_dir / "molecular_fingerprint_matrix.csv"
    fp_df.to_csv(fp_csv, index=False)

    # 4. Target & mechanism registry (CSV + JSON)
    tgt_cols = [
        "canonical_compound_id",
        "original_name",
        "target_name",
        "target_chembl_id",
        "mechanism_of_action",
        "interaction_type",
        "supporting_evidence",
        "evidence_source",
        "confidence",
        "scientific_feature_eligibility",
        "model_input_allowed",
        "quarantine_reason",
        "literature_references",
        "database_identifiers",
    ]
    tgt_df = pd.DataFrame([t.to_dict() for t in targets], columns=tgt_cols)
    assert_no_label_leakage(tgt_df.columns, "chemical_target_mechanism_registry")
    tgt_csv = out_dir / "chemical_target_mechanism_registry.csv"
    tgt_json = out_dir / "chemical_target_mechanism_registry.json"
    tgt_df.to_csv(tgt_csv, index=False)
    tgt_json.write_text(json.dumps([t.to_dict() for t in targets], indent=2), encoding="utf-8")

    # 5. Resolution audit (CSV + JSON)
    audit_df = pd.DataFrame(audit_rows)
    audit_csv = out_dir / "chemical_identity_resolution_audit.csv"
    audit_json = out_dir / "chemical_identity_resolution_audit.json"
    audit_df.to_csv(audit_csv, index=False)
    audit_json.write_text(json.dumps(audit_rows, indent=2), encoding="utf-8")

    # 6. Missing and unsupported features report (CSV + JSON)
    miss_df = pd.DataFrame(missing_rows)
    miss_csv = out_dir / "missing_and_unsupported_features_report.csv"
    miss_json = out_dir / "missing_and_unsupported_features_report.json"
    miss_df.to_csv(miss_csv, index=False)
    miss_json.write_text(json.dumps(missing_rows, indent=2), encoding="utf-8")

    # 7. Compound-to-experimental-contrast mapping
    mapping_rows: list[dict[str, Any]] = []
    if Path(register_path).exists():
        desc_by_id = {d.canonical_compound_id: d for d in descriptors}
        fp_by_id = {f.canonical_compound_id: f for f in fingerprints}
        with open(register_path, encoding="utf-8") as f:
            for row in csv.DictReader(f):
                comp_name = str(row.get("compound_name", "")).strip()
                cid_key = canonicalize_compound_key(comp_name)
                ident_m = seen_cid_keys.get(cid_key)
                desc_m = desc_by_id.get(cid_key)
                fp_m = fp_by_id.get(cid_key)
                group_id = (
                    ident_m.parent_inchikey_connectivity
                    if ident_m and ident_m.parent_inchikey_connectivity
                    else cid_key
                )
                mapping_rows.append(
                    {
                        "dataset_id": row["dataset_id"],
                        "contrast_id": row["contrast_id"],
                        "acceptance_decision": row["acceptance_decision"],
                        "register_compound_name": comp_name,
                        "canonical_compound_id": cid_key,
                        "matched_stage8e_chemical": ident_m is not None,
                        "chemical_class": ident_m.chemical_class if ident_m else "NOT_IN_CANDIDATE_LIST",
                        "compound_group_id_for_splitting": group_id,
                        "scaffold_id_for_splitting": ident_m.murcko_scaffold_smiles if ident_m else None,
                        "study_family_id_for_splitting": row["dataset_id"],
                        "chemical_features_computed": bool(desc_m and desc_m.feature_computed),
                        "chemical_descriptors_available": bool(desc_m and desc_m.model_input_allowed),
                        "chemical_fingerprints_available": bool(fp_m and fp_m.model_input_allowed),
                        "chemical_database_identity_verification": ident_m.database_identity_verification if ident_m else "UNRESOLVED",
                        "chemical_experimental_form_verification": ident_m.experimental_form_verification if ident_m else "UNRESOLVED",
                        "chemical_identity_verification_status": ident_m.identity_verification_status if ident_m else "UNRESOLVED",
                        "chemical_scientific_feature_eligibility": ident_m.scientific_feature_eligibility if ident_m else "NOT_IN_CANDIDATE_LIST",
                        "chemical_quarantine_reason": ident_m.quarantine_reason if ident_m else None,
                        "transcriptomics_register_accepted": row["acceptance_decision"] in ("ACCEPT", "ACCEPT_WITH_LIMITATIONS"),
                        "final_training_eligibility_status": (
                            "PENDING_INDEPENDENT_REVIEW"
                            if row["acceptance_decision"] in ("ACCEPT", "ACCEPT_WITH_LIMITATIONS")
                            else "EXCLUDED_OR_HOLD"
                        ),
                    }
                )
    map_df = pd.DataFrame(mapping_rows)
    assert_no_label_leakage(map_df.columns, "compound_to_experimental_contrast_mapping")
    map_csv = out_dir / "compound_to_experimental_contrast_mapping.csv"
    map_df.to_csv(map_csv, index=False)

    # 8. Coverage report & provenance manifest
    n_resolved = sum(1 for r in identities if r.resolution_status == ResolutionStatus.RESOLVED.value)
    n_partial = sum(1 for r in identities if r.resolution_status == ResolutionStatus.PARTIALLY_RESOLVED.value)
    n_unres = sum(1 for r in identities if r.resolution_status == ResolutionStatus.UNRESOLVED.value)
    n_desc = sum(1 for d in descriptors if d.feature_computed)
    n_desc_eligible = sum(1 for d in descriptors if d.model_input_allowed)
    n_fp = sum(1 for f in fingerprints if f.feature_computed)
    n_fp_eligible = sum(1 for f in fingerprints if f.model_input_allowed)
    n_quarantined = sum(1 for r in identities if r.scientific_feature_eligibility == "QUARANTINED_AMBIGUOUS_IDENTITY")
    n_tgt_chems = len({t.canonical_compound_id for t in targets})
    n_tgt_eligible_chems = len({t.canonical_compound_id for t in targets if t.model_input_allowed})

    cat_counts: dict[str, int] = {}
    for r in identities:
        cat_counts[r.chemical_class] = cat_counts.get(r.chemical_class, 0) + 1

    coverage = {
        "generated_at_utc": datetime.now(timezone.utc).isoformat(),
        "total_candidate_chemicals": len(identities),
        "resolved_identities": n_resolved,
        "partially_resolved_identities": n_partial,
        "unresolved_identities": n_unres,
        "valid_molecular_descriptors": n_desc,
        "eligible_molecular_descriptors_unquarantined": n_desc_eligible,
        "valid_molecular_fingerprints": n_fp,
        "eligible_molecular_fingerprints_unquarantined": n_fp_eligible,
        "quarantined_ambiguous_chemicals": n_quarantined,
        "chemicals_with_supported_targets": n_tgt_chems,
        "chemicals_with_eligible_targets_unquarantined": n_tgt_eligible_chems,
        "total_target_mechanism_records": len(targets),
        "category_breakdown": cat_counts,
        "contrast_mapping_summary": {
            "total_register_contrasts": len(mapping_rows),
            "active_accepted_contrasts": sum(1 for m in mapping_rows if m["transcriptomics_register_accepted"]),
            "active_contrasts_with_computed_chemical_features": sum(
                1 for m in mapping_rows if m["transcriptomics_register_accepted"] and m["chemical_features_computed"]
            ),
            "active_contrasts_with_chemical_descriptors": sum(
                1 for m in mapping_rows if m["transcriptomics_register_accepted"] and m["chemical_descriptors_available"]
            ),
            "active_contrasts_transcriptomics_only_fallback": sum(
                1 for m in mapping_rows if m["transcriptomics_register_accepted"] and not m["chemical_descriptors_available"]
            ),
        },
    }
    cov_json = out_dir / "chemical_feature_coverage_report.json"
    cov_md = out_dir / "chemical_feature_coverage_report.md"
    cov_json.write_text(json.dumps(coverage, indent=2), encoding="utf-8")

    md_lines = [
        "# Stage 8E Chemical Feature Coverage Report",
        "",
        f"- **Generated (UTC):** {coverage['generated_at_utc']}",
        f"- **Total candidate chemicals:** {coverage['total_candidate_chemicals']}",
        f"- **Fully resolved identities (PubChem + CAS + DTXSID + structure/category):** {n_resolved}",
        f"- **Partially resolved identities:** {n_partial}",
        f"- **Unresolved identities:** {n_unres}",
        f"- **Valid RDKit molecular descriptors:** {n_desc}",
        f"- **Valid RDKit Morgan fingerprints:** {n_fp}",
        f"- **Chemicals with ChEMBL-supported targets/MOAs:** {n_tgt_chems} ({len(targets)} records)",
        "",
        "## Chemical Category Breakdown",
        "",
    ]
    for k, v in sorted(cat_counts.items()):
        md_lines.append(f"- `{k}`: {v}")
    cov_md.write_text("\n".join(md_lines) + "\n", encoding="utf-8")

    provenance = {
        "stage": "Stage 8E — Chemical Identity and Molecular Characterization",
        "generated_at_utc": coverage["generated_at_utc"],
        "software_versions": {
            "rdkit": rdkit.__version__,
            "pandas": pd.__version__,
        },
        "fingerprint_parameters": {
            "algorithm": "RDKit Morgan",
            "radius": MORGAN_RADIUS,
            "nbits": MORGAN_NBITS,
            "include_chirality": MORGAN_INCLUDE_CHIRALITY,
        },
        "databases_queried": {
            "PubChem_PUG_REST": "IMPLEMENTED_AND_VALIDATED (https://pubchem.ncbi.nlm.nih.gov/rest/pug)",
            "EPA_CompTox_DTXSID": "PUBCHEM_REGISTRYID_XREF_ONLY (direct EPA CompTox CTX API not queried)",
            "ChEMBL_REST_API": "IMPLEMENTED_AND_VALIDATED (https://www.ebi.ac.uk/chembl/api/data)",
            "CTD": "NOT_IMPLEMENTED (not queried; no CTD targets claimed)",
        },
        "cache_directory": str(cache_dir),
        "governance": {
            "dnt_label_leakage_guard": True,
            "tested_form_separated_from_parent": True,
            "transcriptomics_only_fallback_preserved": True,
            "model_training_initiated": False,
        },
    }
    prov_json = out_dir / "stage8e_data_provenance_manifest.json"
    prov_json.write_text(json.dumps(provenance, indent=2), encoding="utf-8")

    return Stage8EResult(
        total_chemicals=len(identities),
        resolved_count=n_resolved,
        partially_resolved_count=n_partial,
        unresolved_count=n_unres,
        valid_descriptors_count=n_desc,
        valid_fingerprints_count=n_fp,
        supported_targets_count=n_tgt_chems,
        output_dir=str(out_dir),
        provenance_manifest_path=str(prov_json),
        artifacts={
            "identity_csv": str(id_csv),
            "identity_json": str(id_json),
            "descriptor_csv": str(desc_csv),
            "fingerprint_csv": str(fp_csv),
            "target_csv": str(tgt_csv),
            "target_json": str(tgt_json),
            "audit_csv": str(audit_csv),
            "audit_json": str(audit_json),
            "missing_csv": str(miss_csv),
            "missing_json": str(miss_json),
            "coverage_json": str(cov_json),
            "coverage_md": str(cov_md),
            "contrast_mapping_csv": str(map_csv),
            "provenance_json": str(prov_json),
        },
    )


def main() -> None:
    parser = argparse.ArgumentParser(description="Run Stage 8E Chemical Identity and Molecular Characterization.")
    parser.add_argument("--offline-only", action="store_true", help="Use cached responses only without live API calls.")
    parser.add_argument("--output-dir", type=Path, default=DEFAULT_OUT_DIR)
    parser.add_argument("--cache-dir", type=Path, default=DEFAULT_CACHE_DIR)
    args = parser.parse_args()
    res = run_stage8e(output_dir=args.output_dir, cache_dir=args.cache_dir, offline_only=args.offline_only)
    print(json.dumps(res.__dict__, indent=2))


if __name__ == "__main__":
    main()
