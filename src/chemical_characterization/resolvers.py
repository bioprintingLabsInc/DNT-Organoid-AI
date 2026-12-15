"""Authoritative external chemical database resolvers with disk-backed provenance caching."""

from __future__ import annotations

import hashlib
import json
import re
import time
from datetime import datetime, timezone
from pathlib import Path
from typing import Any
from urllib.parse import quote

import requests

from src.chemical_characterization.descriptors import standardize_smiles_with_rdkit
from src.chemical_characterization.governance import (
    canonicalize_compound_key,
    validate_cas_check_digit,
)
from src.chemical_characterization.models import (
    ChemicalCategory,
    ChemicalIdentityRecord,
    ResolutionStatus,
    TargetMechanismRecord,
)

PUBCHEM_BASE = "https://pubchem.ncbi.nlm.nih.gov/rest/pug"
CHEMBL_BASE = "https://www.ebi.ac.uk/chembl/api/data"

CURATED_QUERY_ALIASES: dict[str, str] = {
    "2,6-Di-tert-butylphenol (DTBP)": "2,6-Di-tert-butylphenol",
    "2-Butoxypropanoic acid (2BPA)": "2-Butoxypropanoic acid",
    "Acetamiprid (ACE)": "Acetamiprid",
    "Antioxidant 168 (AO168)": "Tris(2,4-di-tert-butylphenyl) phosphite",
    "Antioxidant 2246 (AO2246)": "2,2'-Methylenebis(6-tert-butyl-4-methylphenol)",
    "BHT-CHO": "3,5-di-tert-butyl-4-hydroxybenzaldehyde",
    "BHT-COOH": "3,5-di-tert-butyl-4-hydroxybenzoic acid",
    "BHT-quinol": "2,6-di-tert-butyl-4-hydroxy-4-methylcyclohexa-2,5-dien-1-one",
    "BHT-quinone (BHT-Q)": "2,6-di-tert-butyl-1,4-benzoquinone",
    "BMAA": "beta-N-Methylamino-L-alanine",
    "Butylated hydroxyanisole (BHA)": "2-tert-Butyl-4-methoxyphenol",
    "Butylated hydroxytoluene (BHT)": "2,6-Di-tert-butyl-4-methylphenol",
    "Lead acetate": "Lead(II) acetate",
    "Cycloxaprid (CYC)": "Cycloxaprid",
    "Cytarabine (Ara-C)": "Cytarabine",
    "DEAB (N,N-diethylaminobenzaldehyde)": "4-(Diethylamino)benzaldehyde",
    "Diethyl phthalate (DEP)": "Diethyl phthalate",
    "Dioxin": "2,3,7,8-Tetrachlorodibenzo-p-dioxin",
    "Dipentyl phthalate (DPP)": "Dipentyl phthalate",
    "Dipropyl phthalate (DPrP)": "Dipropyl phthalate",
    "GDC-0449": "Vismodegib",
    "Imidacloprid (IMI)": "Imidacloprid",
    "Imidaclothiz (IMZ)": "Imidaclothiz",
    "L-ascorbic acid (vitamin C)": "L-ascorbic acid",
    "L-ascorbic acid (Vitamin C)": "L-ascorbic acid",
    "LDE225": "Sonidegib",
    "PD0325901": "Mirdametinib",
    "Propylene glycol butyl ether (PGBE)": "1-Butoxypropan-2-ol",
    "Retinoic acid (all-trans)": "Tretinoin",
    "Tri-n-butyl phosphate (TnBP)": "Tributyl phosphate",
    "Triethyl phosphate (TEP)": "Triethyl phosphate",
    "Triiodothyronine (T3)": "Liothyronine",
    "Triphenyl phosphate (TPHP)": "Triphenyl phosphate",
    "Tris(1,3-dichloro-2-propyl) phosphate (TDCIPP)": "Tris(1,3-dichloro-2-propyl) phosphate",
    "Tris(2-chloroethyl) phosphate (TCEP)": "Tris(2-chloroethyl) phosphate",
    "tert-Butylhydroquinone (TBHQ)": "tert-Butylhydroquinone",
    "β-Estradiol": "Estradiol",
    "Kainate": "Kainic acid",
}

SPECIAL_CATEGORY_OVERRIDES: dict[str, tuple[ChemicalCategory, str]] = {
    "Arsenic": (ChemicalCategory.METAL_OR_INORGANIC, "Metalloid/inorganic arsenic exposure; conventional organic QSAR descriptors not applicable."),
    "Cadmium": (ChemicalCategory.METAL_OR_INORGANIC, "Heavy metal cadmium exposure; conventional organic QSAR descriptors not applicable."),
    "Manganese": (ChemicalCategory.METAL_OR_INORGANIC, "Transition metal manganese exposure; conventional organic QSAR descriptors not applicable."),
    "Lead acetate": (ChemicalCategory.METAL_OR_INORGANIC, "Inorganic/metal salt (lead acetate); conventional organic QSAR descriptors not applicable."),
    "Methylmercury": (ChemicalCategory.ORGANOMETALLIC, "Organometallic mercury compound; standard organic parameterization unreliable."),
    "Maneb": (ChemicalCategory.ORGANOMETALLIC, "Polymeric organomanganese dithiocarbamate fungicide; standard small-molecule organic parameterization unreliable."),
    "PEG 3350": (ChemicalCategory.POLYMER_OR_MACROMOLECULE, "Polyethylene glycol polymer (~3350 Da average MW); no single fixed small-molecule structure."),
    "PVP (polyvinylpyrrolidone)": (ChemicalCategory.POLYMER_OR_MACROMOLECULE, "Polyvinylpyrrolidone polymer; no single fixed small-molecule structure."),
    "Ficoll 400": (ChemicalCategory.POLYMER_OR_MACROMOLECULE, "Polysaccharide copolymer (~400 kDa); no single fixed small-molecule structure."),
    "Glycogen": (ChemicalCategory.POLYMER_OR_MACROMOLECULE, "Branched glucose polysaccharide polymer; no single fixed small-molecule structure."),
    "Exenatide": (ChemicalCategory.PEPTIDE_OR_BIOLOGIC, "39-amino-acid GLP-1 receptor agonist peptide biologic."),
    "Liraglutide": (ChemicalCategory.PEPTIDE_OR_BIOLOGIC, "Acylated GLP-1 analogue peptide biologic."),
    "Semaglutide": (ChemicalCategory.PEPTIDE_OR_BIOLOGIC, "Acylated GLP-1 analogue peptide biologic."),
    "DG": (ChemicalCategory.UNRESOLVED_OR_AMBIGUOUS, "Abbreviation 'DG' in GSE213302 metadata is ambiguous without verified full chemical name in source publication."),
}

GEO_FORM_VERIFICATION_NOTES: dict[str, tuple[str, str]] = {
    "Butylated hydroxyanisole (BHA)": (
        "ISOMER_MIXTURE_AMBIGUITY_IN_GEO",
        "GEO reports 'Butylated hydroxyanisole' / 'BHA' without specifying 2-BHA vs 3-BHA; commercial BHA (CAS 25013-16-5) is a mixture (~90% 3-BHA 2-tert-butyl-4-methoxyphenol, CAS 121-00-6 + ~10% 2-BHA). Mapped to predominant 3-BHA isomer with explicit caveat.",
    ),
    "Dioxin": (
        "CLASS_NAME_AMBIGUOUS_IN_GEO",
        "GEO reports generic 'Dioxin' without specifying congener; mapped to 2,3,7,8-TCDD as standard DNT reference congener with explicit ambiguity caveat.",
    ),
    "Arsenic": (
        "METAL_SALT_FORM_UNSPECIFIED_IN_GEO",
        "GEO reports elemental 'Arsenic' without specifying tested inorganic salt/oxidation state (e.g., sodium arsenite vs arsenate).",
    ),
    "Cadmium": (
        "METAL_SALT_FORM_UNSPECIFIED_IN_GEO",
        "GEO reports elemental 'Cadmium' without specifying tested salt form (e.g., CdCl2).",
    ),
    "Manganese": (
        "METAL_SALT_FORM_UNSPECIFIED_IN_GEO",
        "GEO reports elemental 'Manganese' without specifying tested salt form (e.g., MnCl2).",
    ),
    "Lead acetate": (
        "METAL_SALT_HYDRATE_UNSPECIFIED_IN_GEO",
        "GEO reports 'Lead acetate' (lead(II) acetate); anhydrous vs trihydrate form not specified.",
    ),
    "Monosodium glutamate": (
        "SALT_FORM_EXPLICIT_IN_GEO",
        "GEO explicitly specifies monosodium salt; [Na+] counterion separated from glutamate parent.",
    ),
    "Naproxen sodium": (
        "SALT_FORM_EXPLICIT_IN_GEO",
        "GEO explicitly specifies sodium salt; [Na+] counterion separated from naproxen parent.",
    ),
    "Kainate": (
        "SALT_COUNTERION_UNSPECIFIED_IN_GEO",
        "GEO reports anionic/salt name 'Kainate' without specifying counterion; mapped to kainic acid parent.",
    ),
    "DG": (
        "UNRESOLVED_ABBREVIATION_IN_GEO",
        "GEO metadata reports 'DG' without full chemical name; kept unresolved.",
    ),
}


class CachedChemicalClient:
    """HTTP client with deterministic disk cache and explicit provenance tracking."""

    def __init__(
        self,
        cache_dir: Path = Path("data/cache/stage8e"),
        timeout: float = 15.0,
        min_interval_sec: float = 0.22,
        offline_only: bool = False,
    ) -> None:
        self.cache_dir = Path(cache_dir)
        self.cache_dir.mkdir(parents=True, exist_ok=True)
        self.timeout = timeout
        self.min_interval_sec = min_interval_sec
        self.offline_only = offline_only
        self._last_req_ts = 0.0
        self.session = requests.Session()
        self.session.headers.update({"User-Agent": "DNT-Organoid-AI-Stage8E/1.0"})

    def _cache_path(self, source: str, key: str) -> Path:
        digest = hashlib.sha256(f"{source}:{key}".encode("utf-8")).hexdigest()[:24]
        return self.cache_dir / f"{source}_{digest}.json"

    def get_json(self, source: str, key: str, url: str) -> dict[str, Any]:
        cpath = self._cache_path(source, key)
        if cpath.exists():
            return json.loads(cpath.read_text(encoding="utf-8"))

        if self.offline_only:
            return {
                "source": source,
                "key": key,
                "url": url,
                "status_code": None,
                "ok": False,
                "error": "offline_only_cache_miss",
                "retrieved_at_utc": datetime.now(timezone.utc).isoformat(),
                "payload": None,
            }

        elapsed = time.time() - self._last_req_ts
        if elapsed < self.min_interval_sec:
            time.sleep(self.min_interval_sec - elapsed)

        record: dict[str, Any] = {
            "source": source,
            "key": key,
            "url": url,
            "retrieved_at_utc": datetime.now(timezone.utc).isoformat(),
        }
        try:
            resp = self.session.get(url, timeout=self.timeout, allow_redirects=True)
            self._last_req_ts = time.time()
            record["status_code"] = resp.status_code
            record["ok"] = resp.status_code == 200
            if resp.status_code == 200:
                try:
                    record["payload"] = resp.json()
                except Exception:
                    record["payload"] = {"raw_text": resp.text[:4000]}
                    record["ok"] = False
                    record["error"] = "non_json_response"
            else:
                record["payload"] = None
                record["error"] = f"http_{resp.status_code}"
        except Exception as err:
            self._last_req_ts = time.time()
            record["status_code"] = None
            record["ok"] = False
            record["payload"] = None
            record["error"] = str(err)

        cpath.write_text(json.dumps(record, indent=2), encoding="utf-8")
        return record


def _extract_cas_from_synonyms(synonyms: list[str]) -> str | None:
    for syn in synonyms:
        s = syn.strip()
        if re.fullmatch(r"\d{2,7}-\d{2}-\d", s) and validate_cas_check_digit(s):
            return s
    return None


def _candidate_query_terms(original_name: str) -> list[str]:
    terms: list[str] = []
    if original_name in CURATED_QUERY_ALIASES:
        terms.append(CURATED_QUERY_ALIASES[original_name])
    terms.append(original_name)
    stripped = re.sub(r"\s*\([^)]*\)\s*", " ", original_name).strip()
    if stripped and stripped not in terms:
        terms.append(stripped)
    return terms


def resolve_chemical_identity(
    original_name: str,
    client: CachedChemicalClient,
) -> tuple[ChemicalIdentityRecord, dict[str, Any], list[TargetMechanismRecord]]:
    """Resolve identity, RDKit standardization, and targets/MOAs for one compound."""
    cid_key = canonicalize_compound_key(original_name)
    override = SPECIAL_CATEGORY_OVERRIDES.get(original_name)

    if override and override[0] == ChemicalCategory.UNRESOLVED_OR_AMBIGUOUS:
        rec = ChemicalIdentityRecord(
            canonical_compound_id=cid_key,
            original_name=original_name,
            standardized_name=None,
            chemical_class=ChemicalCategory.UNRESOLVED_OR_AMBIGUOUS.value,
            tested_chemical_form=original_name,
            geo_tested_form_verification="UNRESOLVED_ABBREVIATION_IN_GEO",
            database_identity_verification="UNRESOLVED",
            experimental_form_verification="UNRESOLVED_ABBREVIATION_IN_GEO",
            identity_verification_status="DB:UNRESOLVED | EXP:UNRESOLVED_ABBREVIATION_IN_GEO",
            scientific_feature_eligibility="QUARANTINED_AMBIGUOUS_IDENTITY",
            quarantine_reason=override[1],
            resolution_status=ResolutionStatus.UNRESOLVED.value,
            resolution_sources=[],
            resolution_notes=override[1],
        )
        return rec, {"pubchem_xlogp": None, "pubchem_mw": None, "errors": []}, []

    # 1. PubChem lookup (with multi-CID ambiguity check and CAS-to-CID round-trip verification)
    pubchem_props: dict[str, Any] = {}
    pubchem_cid: int | None = None
    pubchem_candidate_cids_count = 0
    cas_roundtrip_verified = False
    dtxsid: str | None = None
    synonyms: list[str] = []
    cas_rn: str | None = None
    sources_used: list[str] = []
    errors: list[str] = []
    matched_query: str | None = None

    prop_fields = (
        "CanonicalSMILES,IsomericSMILES,InChI,InChIKey,MolecularFormula,"
        "MolecularWeight,XLogP,TPSA,HBondDonorCount,HBondAcceptorCount,"
        "RotatableBondCount,HeavyAtomCount,Charge,Title"
    )
    for term in _candidate_query_terms(original_name):
        cids_url = f"{PUBCHEM_BASE}/compound/name/{quote(term)}/cids/JSON"
        cids_res = client.get_json("pubchem_cids", term, cids_url)
        if cids_res.get("ok") and isinstance(cids_res.get("payload"), dict):
            cids_list = cids_res["payload"].get("IdentifierList", {}).get("CID", [])
            if cids_list:
                pubchem_candidate_cids_count = len(cids_list)

        url = f"{PUBCHEM_BASE}/compound/name/{quote(term)}/property/{prop_fields}/JSON"
        res = client.get_json("pubchem_props", term, url)
        if res.get("ok") and isinstance(res.get("payload"), dict):
            props = res["payload"].get("PropertyTable", {}).get("Properties", [])
            if props:
                pubchem_props = props[0]
                pubchem_cid = int(pubchem_props["CID"])
                if pubchem_candidate_cids_count == 0:
                    pubchem_candidate_cids_count = len(props)
                matched_query = term
                sources_used.append("PubChem")
                break
        elif res.get("error") and res["error"] != "http_404":
            errors.append(f"pubchem_props:{term}:{res['error']}")

    if pubchem_cid is not None:
        xref_url = f"{PUBCHEM_BASE}/compound/cid/{pubchem_cid}/xrefs/RegistryID/JSON"
        xref_res = client.get_json("pubchem_xrefs", str(pubchem_cid), xref_url)
        if xref_res.get("ok") and isinstance(xref_res.get("payload"), dict):
            infos = xref_res["payload"].get("InformationList", {}).get("Information", [])
            if infos:
                reg_ids = infos[0].get("RegistryID", [])
                dtxs = [x for x in reg_ids if isinstance(x, str) and x.startswith("DTXSID")]
                if dtxs:
                    dtxsid = dtxs[0]
                    sources_used.append("EPA_CompTox_DTXSID_via_PubChem")

        syn_url = f"{PUBCHEM_BASE}/compound/cid/{pubchem_cid}/synonyms/JSON"
        syn_res = client.get_json("pubchem_syns", str(pubchem_cid), syn_url)
        if syn_res.get("ok") and isinstance(syn_res.get("payload"), dict):
            infos = syn_res["payload"].get("InformationList", {}).get("Information", [])
            if infos:
                synonyms = [str(s) for s in infos[0].get("Synonym", [])[:50]]
                cand_cases = [
                    s.strip()
                    for s in synonyms
                    if re.fullmatch(r"\d{2,7}-\d{2}-\d", s.strip()) and validate_cas_check_digit(s.strip())
                ]
                for cand_cas in cand_cases[:5]:
                    cas_cids_url = f"{PUBCHEM_BASE}/compound/name/{quote(cand_cas)}/cids/JSON"
                    cas_res = client.get_json("pubchem_cas_cids", cand_cas, cas_cids_url)
                    if cas_res.get("ok") and isinstance(cas_res.get("payload"), dict):
                        cas_cids = cas_res["payload"].get("IdentifierList", {}).get("CID", [])
                        if pubchem_cid in cas_cids:
                            cas_rn = cand_cas
                            cas_roundtrip_verified = True
                            break
                if cas_rn is None and cand_cases:
                    cas_rn = cand_cases[0]

    # 2. RDKit structure standardization
    raw_iso_smi = pubchem_props.get("SMILES") or pubchem_props.get("IsomericSMILES")
    raw_canon_smi = pubchem_props.get("ConnectivitySMILES") or pubchem_props.get("CanonicalSMILES") or raw_iso_smi
    rd_std = standardize_smiles_with_rdkit(raw_iso_smi or raw_canon_smi)

    # Determine chemical category
    if override is not None:
        chem_cat, cat_note = override
    elif rd_std.get("valid"):
        if rd_std.get("has_multiple_frags"):
            chem_cat = ChemicalCategory.SALT_OR_IONIC_ORGANIC
            cat_note = f"Salt/ionic organic form with counterion ({rd_std.get('salt_or_counterion')}); parent standardized."
        else:
            chem_cat = ChemicalCategory.ORGANIC_SMALL_MOLECULE
            cat_note = "Standard organic small molecule."
    elif pubchem_cid is not None:
        chem_cat = ChemicalCategory.UNRESOLVED_OR_AMBIGUOUS
        cat_note = "PubChem CID resolved without valid RDKit SMILES structure."
    else:
        chem_cat = ChemicalCategory.UNRESOLVED_OR_AMBIGUOUS
        cat_note = "Failed to resolve in PubChem."

    if rd_std.get("valid"):
        sources_used.append("RDKit")

    # Determine resolution status, GEO tested-form verification status, and quarantine eligibility
    geo_verif_entry = GEO_FORM_VERIFICATION_NOTES.get(original_name)
    geo_verif_status = geo_verif_entry[0] if geo_verif_entry else "NAME_ONLY_FROM_GEO"
    if geo_verif_entry:
        cat_note = f"{cat_note} {geo_verif_entry[1]}".strip()

    ambiguous_geo_statuses = {
        "ISOMER_MIXTURE_AMBIGUITY_IN_GEO",
        "CLASS_NAME_AMBIGUOUS_IN_GEO",
        "METAL_SALT_FORM_UNSPECIFIED_IN_GEO",
        "METAL_SALT_HYDRATE_UNSPECIFIED_IN_GEO",
        "SALT_COUNTERION_UNSPECIFIED_IN_GEO",
    }

    is_quarantined_ambiguous = geo_verif_status in ambiguous_geo_statuses or chem_cat == ChemicalCategory.UNRESOLVED_OR_AMBIGUOUS
    is_small_mol = chem_cat in (ChemicalCategory.ORGANIC_SMALL_MOLECULE, ChemicalCategory.SALT_OR_IONIC_ORGANIC)



    if geo_verif_entry:
        exp_verif_status = geo_verif_status
    elif rd_std.get("stereoisomer_note") == "unspecified_stereocenter_or_racemic":
        exp_verif_status = "NAME_ONLY_FROM_GEO_STEREO_UNSPECIFIED_OR_RACEMIC"
    else:
        exp_verif_status = "NAME_ONLY_FROM_GEO_UNVERIFIED_EXPERIMENTAL_FORM"



    if is_quarantined_ambiguous:
        sci_elig = "QUARANTINED_AMBIGUOUS_IDENTITY"
        quar_reason = cat_note
    elif is_small_mol and rd_std.get("valid"):
        sci_elig = "ELIGIBLE"
        quar_reason = None
    else:
        sci_elig = "NOT_APPLICABLE"
        quar_reason = None

    # 3. ChEMBL lookup (prefer exact InChIKey match, fallback to name search)
    chembl_id: str | None = None
    target_records: list[TargetMechanismRecord] = []
    inchikey_for_chembl = rd_std.get("tested_inchikey") or pubchem_props.get("InChIKey")
    if inchikey_for_chembl:
        c_url = f"{CHEMBL_BASE}/molecule/{quote(inchikey_for_chembl)}.json"
        c_res = client.get_json("chembl_inchikey", inchikey_for_chembl, c_url)
        if c_res.get("ok") and isinstance(c_res.get("payload"), dict):
            chembl_id = c_res["payload"].get("molecule_chembl_id")
    if not chembl_id:
        q_term = matched_query or _candidate_query_terms(original_name)[0]
        s_url = f"{CHEMBL_BASE}/molecule/search.json?q={quote(q_term)}&limit=3"
        s_res = client.get_json("chembl_search", q_term, s_url)
        if s_res.get("ok") and isinstance(s_res.get("payload"), dict):
            mols = s_res["payload"].get("molecules", [])
            for m in mols:
                m_ik = (m.get("molecule_structures") or {}).get("standard_inchi_key")
                m_pref = (m.get("pref_name") or "").strip().lower()
                if (inchikey_for_chembl and m_ik == inchikey_for_chembl) or (m_pref == q_term.strip().lower()):
                    chembl_id = m.get("molecule_chembl_id")
                    break

    if chembl_id:
        sources_used.append("ChEMBL")
        mec_url = f"{CHEMBL_BASE}/mechanism.json?molecule_chembl_id={quote(chembl_id)}"
        mec_res = client.get_json("chembl_mec", chembl_id, mec_url)
        if mec_res.get("ok") and isinstance(mec_res.get("payload"), dict):
            for mec in mec_res["payload"].get("mechanisms", []):
                t_id = mec.get("target_chembl_id")
                t_name = None
                if t_id:
                    t_url = f"{CHEMBL_BASE}/target/{quote(str(t_id))}.json"
                    t_res = client.get_json("chembl_target", str(t_id), t_url)
                    if t_res.get("ok") and isinstance(t_res.get("payload"), dict):
                        t_name = t_res["payload"].get("pref_name")
                refs = [
                    f"{r.get('ref_type')}:{r.get('ref_id')}"
                    for r in (mec.get("mechanism_refs") or [])
                    if r.get("ref_id")
                ]
                target_records.append(
                    TargetMechanismRecord(
                        canonical_compound_id=cid_key,
                        original_name=original_name,
                        target_name=t_name,
                        target_chembl_id=t_id,
                        mechanism_of_action=mec.get("mechanism_of_action"),
                        interaction_type=mec.get("action_type"),
                        supporting_evidence=f"ChEMBL curated mechanism (direct_interaction={mec.get('direct_interaction')}, max_phase={mec.get('max_phase')})",
                        evidence_source="ChEMBL",
                        confidence="HIGH" if mec.get("direct_interaction") == 1 else "MEDIUM",
                        scientific_feature_eligibility="QUARANTINED_AMBIGUOUS_IDENTITY" if is_quarantined_ambiguous else "ELIGIBLE",
                        model_input_allowed=not is_quarantined_ambiguous,
                        quarantine_reason=quar_reason,
                        literature_references="; ".join(refs) if refs else "ChEMBL_curated",
                        database_identifiers=f"ChEMBL:{chembl_id}" + (f"; Target:{t_id}" if t_id else ""),
                    )
                )

    if pubchem_cid is not None and cas_roundtrip_verified:
        db_verif_status = "PUBCHEM_CAS_ROUNDTRIP_VERIFIED"
    elif pubchem_cid is not None:
        db_verif_status = "PUBCHEM_RESOLVED_NO_CAS_ROUNDTRIP"
    elif chembl_id is not None:
        db_verif_status = "CHEMBL_ONLY"
    else:
        db_verif_status = "UNRESOLVED"

    id_verif_status = f"DB:{db_verif_status} | EXP:{exp_verif_status}"

    if pubchem_cid is not None and (rd_std.get("valid") or override is not None):
        if geo_verif_status in ambiguous_geo_statuses:
            res_status = ResolutionStatus.PARTIALLY_RESOLVED.value
        elif cas_rn and dtxsid:
            res_status = ResolutionStatus.RESOLVED.value
        else:
            res_status = ResolutionStatus.PARTIALLY_RESOLVED.value
    elif pubchem_cid is not None or chembl_id is not None:
        res_status = ResolutionStatus.PARTIALLY_RESOLVED.value
    else:
        res_status = ResolutionStatus.UNRESOLVED.value

    std_name = pubchem_props.get("Title") or matched_query
    pub_xlogp = None
    pub_mw = None
    try:
        if pubchem_props.get("XLogP") is not None:
            pub_xlogp = float(pubchem_props["XLogP"])
    except (TypeError, ValueError):
        pass
    try:
        if pubchem_props.get("MolecularWeight") is not None:
            pub_mw = float(pubchem_props["MolecularWeight"])
    except (TypeError, ValueError):
        pass

    identity = ChemicalIdentityRecord(
        canonical_compound_id=cid_key,
        original_name=original_name,
        standardized_name=std_name,
        synonyms=synonyms,
        cas_rn=cas_rn,
        pubchem_cid=pubchem_cid,
        pubchem_candidate_cids_count=pubchem_candidate_cids_count,
        cas_roundtrip_verified=cas_roundtrip_verified,
        comptox_dtxsid=dtxsid,
        dtxsid_source="PUBCHEM_REGISTRYID_XREF" if dtxsid else None,
        chembl_id=chembl_id,
        canonical_smiles=rd_std.get("tested_canonical_smiles") or raw_canon_smi,
        isomeric_smiles=rd_std.get("tested_isomeric_smiles") or raw_iso_smi,
        inchi=rd_std.get("tested_inchi") or pubchem_props.get("InChI"),
        inchikey=rd_std.get("tested_inchikey") or pubchem_props.get("InChIKey"),
        parent_canonical_smiles=rd_std.get("parent_canonical_smiles"),
        parent_isomeric_smiles=rd_std.get("parent_isomeric_smiles"),
        parent_inchikey=rd_std.get("parent_inchikey"),
        parent_inchikey_connectivity=rd_std.get("parent_inchikey_connectivity"),
        murcko_scaffold_smiles=rd_std.get("murcko_scaffold_smiles"),
        molecular_formula=rd_std.get("tested_formula") or pubchem_props.get("MolecularFormula"),
        chemical_class=chem_cat.value,
        tested_chemical_form=original_name,
        geo_tested_form_verification=geo_verif_status,
        database_identity_verification=db_verif_status,
        experimental_form_verification=exp_verif_status,
        identity_verification_status=id_verif_status,
        scientific_feature_eligibility=sci_elig,
        quarantine_reason=quar_reason,
        parent_compound=std_name if chem_cat in (ChemicalCategory.ORGANIC_SMALL_MOLECULE, ChemicalCategory.SALT_OR_IONIC_ORGANIC) else None,
        salt_or_counterion=rd_std.get("salt_or_counterion"),
        stereoisomer_note=rd_std.get("stereoisomer_note"),
        resolution_status=res_status,
        resolution_sources=sources_used,
        resolution_notes=cat_note,
    )
    return identity, {"pubchem_xlogp": pub_xlogp, "pubchem_mw": pub_mw, "errors": errors}, target_records
