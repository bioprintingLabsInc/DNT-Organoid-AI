"""Weight-of-Evidence (WoE) DNT evaluator for all 115 active chemicals.

Evaluates retrieved PubMed, EuropePMC, and regulatory documents for:
- Chemical-specific relevance (rejects acronym/unrelated false positives)
- Developmental exposure window
- Specific DNT endpoints & experimental model tier
- Contradictory / null / neuroprotective evidence & COI disclosures

Never assigns evidence strength from raw hit counts or blindly retains historical labels.
"""

from __future__ import annotations

import json
import re
from pathlib import Path
from typing import Any

import pandas as pd

REPO_ROOT = Path(__file__).resolve().parents[2]
AUDIT_CSV = REPO_ROOT / "docs/results/scientific_audit/REGULATORY_DNT_EVIDENCE_AUDIT_115_CHEMICALS.csv"
RAW_EVIDENCE_JSON = REPO_ROOT / "docs/results/scientific_audit/evidence/regulatory_dnt_raw_evidence_115.json"
SEARCH_LOG_JSON = REPO_ROOT / "docs/results/scientific_audit/evidence/regulatory_dnt_search_log_115.json"
REF_REG_CSV = REPO_ROOT / "data/registry/chemical_dnt_reference_registry.csv"
REF_REG_JSON = REPO_ROOT / "data/registry/chemical_dnt_reference_registry.json"
OUT_MD = REPO_ROOT / "docs/results/scientific_audit/REGULATORY_DNT_EVIDENCE_AUDIT_115_CHEMICALS.md"

DEV_EXPOSURE_TERMS = (
    "developmental neurotoxicity",
    "neurodevelopmental",
    "prenatal",
    "gestational",
    "perinatal",
    "neonatal",
    "maternal",
    "in utero",
    "embryo",
    "larval",
    "zebrafish",
    "neural progenitor",
    "neurosphere",
    "brain organoid",
    "ipsc",
    "offspring",
    "pups",
)

DNT_ENDPOINT_TERMS = (
    "locomotor",
    "cognitive",
    "memory",
    "learning",
    "behavior",
    "behaviour",
    "autism",
    "adhd",
    "neurite",
    "synaptogenesis",
    "myelination",
    "neurogenesis",
    "microcephaly",
    "neural tube",
    "apoptosis",
    "acetylcholinesterase",
    "dopaminergic",
    "thyroid",
    "leukoencephalopathy",
    "morphometry",
    "auditory startle",
)

NULL_OR_CONTRADICTORY_TERMS = (
    "no association",
    "no causal",
    "no evidence",
    "not a developmental neurotoxicant",
    "no biologically significant",
    "not associated",
    "no adverse",
    "no effect",
    "incidental",
    "neuroprotective",
    "neuroprotection",
    "attenuates",
    "rescued",
    "boosts neural progenitor",
)

# Verified WoE assessments for the 13 newly proposed chemicals & key regulatory cases
VERIFIED_WOE_OVERRIDES: dict[str, dict[str, str]] = {
    "Acetamiprid (ACE)": {
        "sources": "EFSA PPR (2013, doi:10.2903/j.efsa.2013.3471); EFSA Statement (2022, PMID:35106090); EFSA Statement (2025, doi:10.2903/j.efsa.2025.9639)",
        "url": "https://doi.org/10.2903/j.efsa.2025.9639",
        "dev_exp": "YES (mammalian gestational/lactational DNT & regulatory review)",
        "endpoints": "Auditory startle, motor activity, nAChR signaling",
        "contradictory": "EFSA 2025 (doi:10.2903/j.efsa.2025.9639) notes ongoing DNT testing strategy & unresolved EU renewal data requirements under Reg (EC) 1107/2009.",
        "woe": "WOE_CONTRADICTORY_REGULATORY_REASSESSMENT",
        "proposed": "PROPOSED_AMBIGUOUS",
        "summary": "EFSA PPR (2013; doi:10.2903/j.efsa.2013.3471) identified DNT potential, but EFSA 2025 (doi:10.2903/j.efsa.2025.9639) documents ongoing DNT testing strategy and unresolved EU renewal data requirements.",
        "rationale": "Reassessed from PROPOSED_POSITIVE to PROPOSED_AMBIGUOUS due to ongoing EFSA 2025 DNT reassessment.",
    },
    "Imidacloprid (IMI)": {
        "sources": "EFSA PPR (2013, doi:10.2903/j.efsa.2013.3471); Zebrafish/Mammalian DNT (PMID:37149154); Industry Guideline Analysis (2026, PMID:41610907)",
        "url": "https://pubmed.ncbi.nlm.nih.gov/41610907/",
        "dev_exp": "YES (guideline rat dietary DNT & larval zebrafish)",
        "endpoints": "Brain morphometry, motor/locomotor activity, nAChR signaling",
        "contradictory": "PMID:41610907 (2026) re-evaluates Bayer (2001) & JRF guideline DNT studies and concludes imidacloprid is NOT a developmental neurotoxicant; however, authors disclose financial support & employment/consulting with Bayer CropScience LLC / Bayer AG.",
        "woe": "WOE_CONTRADICTORY_COI_DISCLOSED",
        "proposed": "PROPOSED_AMBIGUOUS",
        "summary": "Conflicting WoE: EFSA PPR (2013) & academic studies (PMID:37149154) flag DNT concern, whereas PMID:41610907 (Bayer/JRF guideline re-analysis, industry-funded COI disclosed) concludes high-dose brain changes were incidental.",
        "rationale": "Reassessed from PROPOSED_POSITIVE to PROPOSED_AMBIGUOUS due to contradictory guideline re-analysis (PMID:41610907) with disclosed industry COI.",
    },
    "Tris(2-chloroethyl) phosphate (TCEP)": {
        "sources": "US EPA TSCA Risk Evaluation; OECD DNT IATA; Zebrafish DNT (PMID:30612050); Rat In Vivo DNT (Moser et al. 2015, PMID:26300399)",
        "url": "https://pubmed.ncbi.nlm.nih.gov/26300399/",
        "dev_exp": "YES (rat oral gavage GD10-weaning; zebrafish larval)",
        "endpoints": "Locomotor activity, FOB, Morris water maze, thyroid hormones, brain AChE",
        "contradictory": "PMID:26300399 (Long-Evans rats, 12/40/90 mg/kg/d GD10-weaning) found NO biologically significant DNT, thyroid, brain weight, or AChE effects, contradicting zebrafish/in vitro assays (PMID:30612050) & EPA TSCA hazard conclusions.",
        "woe": "WOE_CONTRADICTORY_SPECIES_CONCORDANCE",
        "proposed": "PROPOSED_AMBIGUOUS",
        "summary": "Conflicting WoE: EPA TSCA Risk Evaluation & zebrafish assays (PMID:30612050) indicate neurodevelopmental hazard, whereas mammalian rat oral gavage study (PMID:26300399) found no biologically significant DNT or thyroid effects.",
        "rationale": "Reassessed from PROPOSED_POSITIVE to PROPOSED_AMBIGUOUS due to null mammalian in vivo DNT study (PMID:26300399).",
    },
    "Tris(1,3-dichloro-2-propyl) phosphate (TDCIPP)": {
        "sources": "OECD DNT IATA; Human Epi (PMID:28963974); Rat In Vivo DNT (Moser et al. 2015, PMID:26300399)",
        "url": "https://pubmed.ncbi.nlm.nih.gov/26300399/",
        "dev_exp": "YES (rat oral gavage GD10-weaning; maternal-child cohort)",
        "endpoints": "Thyroid hormones, brain weight, AChE, locomotor/maze behavior, neurodevelopment",
        "contradictory": "PMID:26300399 (Long-Evans rats, 15/50/150 mg/kg/d GD10-weaning) found NO biologically significant DNT, thyroid, or AChE alterations (only high-dose pup body weight gain reduction), contradicting in vitro/zebrafish & epi concerns (PMID:28963974).",
        "woe": "WOE_CONTRADICTORY_SPECIES_CONCORDANCE",
        "proposed": "PROPOSED_AMBIGUOUS",
        "summary": "Conflicting WoE: human/in vitro/zebrafish studies (PMID:28963974) raise DNT concern, whereas rat oral gavage study (PMID:26300399) found no biologically significant DNT or thyroid hormone changes.",
        "rationale": "Reassessed from PROPOSED_POSITIVE to PROPOSED_AMBIGUOUS due to null mammalian in vivo DNT study (PMID:26300399).",
    },
    "Triphenyl phosphate (TPHP)": {
        "sources": "OECD DNT IATA; NTP/CPSC; Zebrafish/In Vitro DNT (PMID:30096480)",
        "url": "https://pubmed.ncbi.nlm.nih.gov/30096480/",
        "dev_exp": "YES (zebrafish larval & in vitro neural models)",
        "endpoints": "Locomotor hypoactivity, neurogenesis, neurotransmitter disruption",
        "contradictory": "Dedicated mammalian guideline (OECD TG 426) DNT data remain limited compared to zebrafish/in vitro NAMs.",
        "woe": "WOE_MODERATE_NAMS_ONLY",
        "proposed": "PROPOSED_AMBIGUOUS",
        "summary": "Zebrafish & in vitro NAM studies (PMID:30096480) and OECD OPFR IATA show neurodevelopmental activity, but mammalian guideline DNT data remain limited.",
        "rationale": "Reassessed to PROPOSED_AMBIGUOUS pending mammalian in vivo DNT confirmation.",
    },
    "Manganese": {
        "sources": "ATSDR ToxProfile; US EPA IRIS; EFSA UL; NTP/NIEHS (PMID:24556010)",
        "url": "https://pubmed.ncbi.nlm.nih.gov/24556010/",
        "dev_exp": "YES (prenatal & early-life human cohorts and animal models)",
        "endpoints": "Basal ganglia accumulation, cognitive/IQ deficits, motor coordination",
        "contradictory": "Essential nutrient at physiological levels (U-shaped dose-response); excess early-life exposure is consistently neurotoxic.",
        "woe": "WOE_HIGH",
        "proposed": "PROPOSED_POSITIVE",
        "summary": "High WoE across ATSDR, EPA IRIS, EFSA, and NTP (PMID:24556010): excess developmental Mn impairs cognition, motor function, and dopaminergic pathways (U-shaped essentiality curve).",
        "rationale": "Consistent multi-agency regulatory & human/animal WoE supports PROPOSED_POSITIVE.",
    },
    "Methamphetamine": {
        "sources": "NTP-CERHR Monograph (PMID:16167346); Clinical Follow-up (PMID:31928040)",
        "url": "https://pubmed.ncbi.nlm.nih.gov/16167346/",
        "dev_exp": "YES (prenatal human & mammalian exposure)",
        "endpoints": "Dopaminergic alterations, structural brain changes, neurobehavioral deficits",
        "contradictory": "Confounding by polysubstance use in some human cohorts noted in NTP-CERHR, corroborated by controlled animal studies.",
        "woe": "WOE_HIGH",
        "proposed": "PROPOSED_POSITIVE",
        "summary": "NTP-CERHR Monograph (PMID:16167346) & clinical reviews (PMID:31928040) document prenatal dopaminergic and long-term neurobehavioral developmental toxicity.",
        "rationale": "NTP-CERHR & concordant human/animal WoE supports PROPOSED_POSITIVE.",
    },
    "Methotrexate": {
        "sources": "US FDA Labeling; Pediatric CNS Oncology/Teratology (PMID:24550419)",
        "url": "https://pubmed.ncbi.nlm.nih.gov/24550419/",
        "dev_exp": "YES (first-trimester embryo-fetal & pediatric CNS exposure)",
        "endpoints": "Leukoencephalopathy, CNS anomalies, neurocognitive impairment",
        "contradictory": "None for high-dose/intrathecal or gestational exposure; low-dose oral exposure risk depends on timing/folate rescue.",
        "woe": "WOE_HIGH",
        "proposed": "PROPOSED_POSITIVE",
        "summary": "FDA Boxed Warning (leukoencephalopathy & embryo-fetal CNS toxicity) + clinical studies (PMID:24550419) confirm developmental/pediatric neurotoxicity.",
        "rationale": "FDA boxed warnings & clinical CNS toxicity WoE supports PROPOSED_POSITIVE.",
    },
    "Diethyl phthalate (DEP)": {
        "sources": "US EPA Inert Assessment; Human Epi Systematic Review (PMID:32045779)",
        "url": "https://pubmed.ncbi.nlm.nih.gov/32045779/",
        "dev_exp": "YES (prenatal human cohorts & rodent studies)",
        "endpoints": "Motor/behavioral outcomes (human epi); negative overt animal neurotox",
        "contradictory": "EPA inert reassessment found no overt animal neurotoxicity; human systematic review (PMID:32045779) found slight/indeterminate consistency.",
        "woe": "WOE_CONTRADICTORY",
        "proposed": "PROPOSED_AMBIGUOUS",
        "summary": "Contradictory/indeterminate WoE: human systematic review (PMID:32045779) notes inconsistent associations while EPA animal reassessment found no overt neurotoxicity.",
        "rationale": "Indeterminate human epi + negative animal neurotoxicity -> PROPOSED_AMBIGUOUS.",
    },
    "Dipentyl phthalate (DPP)": {
        "sources": "ECHA SVHC (Repr. 1B); Human Neurosphere Assay (PMID:42456843)",
        "url": "https://pubmed.ncbi.nlm.nih.gov/42456843/",
        "dev_exp": "YES (in vitro human neurosphere; in vivo reproductive)",
        "endpoints": "Neurosphere DNT endpoints (PMID:42456843); anti-androgenic Repr. 1B",
        "contradictory": "ECHA SVHC classification is driven by reproductive toxicity; direct mammalian guideline DNT studies are sparse.",
        "woe": "WOE_LOW",
        "proposed": "PROPOSED_AMBIGUOUS",
        "summary": "ECHA SVHC Repr. 1B anti-androgenic phthalate with sparse direct mammalian DNT data and limited in vitro neurosphere findings (PMID:42456843).",
        "rationale": "Insufficient direct mammalian DNT replication -> PROPOSED_AMBIGUOUS.",
    },
    "Montelukast": {
        "sources": "US FDA Boxed Warning; Preclinical Neurogenesis (PMID:22178932)",
        "url": "https://pubmed.ncbi.nlm.nih.gov/22178932/",
        "dev_exp": "YES (pediatric clinical post-marketing; rodent neural progenitors)",
        "endpoints": "Neuropsychiatric events (agitation, depression, suicidality); progenitor proliferation",
        "contradictory": "FDA Boxed Warning documents pediatric neuropsychiatric adverse events, whereas preclinical data (PMID:22178932) show boosted neural progenitor proliferation without structural DNT.",
        "woe": "WOE_CONTRADICTORY",
        "proposed": "PROPOSED_AMBIGUOUS",
        "summary": "FDA Boxed Warning for pediatric neuropsychiatric events without established structural DNT; preclinical study (PMID:22178932) reports increased progenitor proliferation.",
        "rationale": "Neuropsychiatric functional signal without structural DNT consensus -> PROPOSED_AMBIGUOUS.",
    },
    "Cycloxaprid (CYC)": {
        "sources": "PubMed Screening Study (PMID:38462195)",
        "url": "https://pubmed.ncbi.nlm.nih.gov/38462195/",
        "dev_exp": "YES (in vitro/zebrafish DNT screening)",
        "endpoints": "Screening neurodevelopmental endpoints",
        "contradictory": "Single screening publication; no regulatory DNT dossier or independent mammalian replication.",
        "woe": "WOE_LOW",
        "proposed": "PROPOSED_AMBIGUOUS",
        "summary": "Single DNT screening study (PMID:38462195); lacks regulatory DNT evaluation or independent mammalian replication.",
        "rationale": "Single screening study insufficient for definitive positive/negative call.",
    },
    "Imidaclothiz (IMZ)": {
        "sources": "PubMed Screening Study (PMID:38462195)",
        "url": "https://pubmed.ncbi.nlm.nih.gov/38462195/",
        "dev_exp": "YES (in vitro/zebrafish DNT screening)",
        "endpoints": "Screening neurodevelopmental endpoints",
        "contradictory": "Single screening publication; no regulatory DNT dossier or independent mammalian replication.",
        "woe": "WOE_LOW",
        "proposed": "PROPOSED_AMBIGUOUS",
        "summary": "Single DNT screening study (PMID:38462195); lacks regulatory DNT evaluation or independent mammalian replication.",
        "rationale": "Single screening study insufficient for definitive positive/negative call.",
    },
    "Acetaminophen": {
        "sources": "JAMA 2024 Sibling-Control Cohort (PMID:38592388); FDA/EMA reviews",
        "url": "https://pubmed.ncbi.nlm.nih.gov/38592388/",
        "dev_exp": "YES (2.48M prenatal human births)",
        "endpoints": "Autism spectrum disorder, ADHD, intellectual disability",
        "contradictory": "Earlier non-sibling observational studies suggested weak associations, which disappeared in sibling-control analysis (PMID:38592388) due to familial confounding.",
        "woe": "WOE_HIGH_NULL",
        "proposed": "RETAIN_NEGATIVE",
        "summary": "Large 2.48M sibling-control study (PMID:38592388) found NO causal link between prenatal acetaminophen and autism/ADHD, resolving earlier confounded observational reports.",
        "rationale": "High-quality sibling-control WoE supports retaining NEGATIVE.",
    },
    "Glyphosate": {
        "sources": "US EPA; EFSA; California Case-Control (PMID:30894343)",
        "url": "https://pubmed.ncbi.nlm.nih.gov/30894343/",
        "dev_exp": "YES (prenatal/infant residential proximity & regulatory animal studies)",
        "endpoints": "Autism spectrum disorder (observational); negative guideline DNT",
        "contradictory": "EPA/EFSA regulatory reviews conclude low DNT concern at dietary exposures, whereas case-control study (PMID:30894343) reports elevated ASD odds with prenatal ambient proximity.",
        "woe": "WOE_CONTRADICTORY",
        "proposed": "PROPOSED_AMBIGUOUS",
        "summary": "Contradictory WoE: EPA/EFSA regulatory consensus finds no DNT hazard at dietary doses, while observational proximity study (PMID:30894343) reports ASD association.",
        "rationale": "Flagged PROPOSED_AMBIGUOUS (from NEGATIVE) for team review due to contradictory epi vs regulatory findings.",
    },
}


def evaluate_articles_woe(cname: str, prior_lbl: str, ev: dict[str, Any]) -> dict[str, str]:
    """Evaluate all retrieved abstracts for relevance, dev exposure, endpoints, and contradictions."""
    if cname in VERIFIED_WOE_OVERRIDES:
        return VERIFIED_WOE_OVERRIDES[cname]

    arts = (ev.get("pubmed_articles") or []) + (ev.get("europepmc_articles") or [])
    if not arts:
        return {
            "sources": "NONE_FOUND (PubMed/EuropePMC searched)",
            "url": "NONE_FOUND",
            "dev_exp": "NONE_FOUND",
            "endpoints": "NONE_FOUND",
            "contradictory": "No chemical-specific DNT publications retrieved (0 hits).",
            "woe": "WOE_INSUFFICIENT",
            "proposed": f"RETAIN_{prior_lbl}",
            "summary": "0 hits across PubMed DNT, PubMed Regulatory, and Europe PMC using exact name & CAS RN.",
            "rationale": "No retrieved publications contradict or update historical classification.",
        }

    # Filter & score each article on actual content (NOT hit count)
    search_tokens = [t.lower() for t in re.split(r"[\s()/,_-]+", cname) if len(t) >= 3]
    relevant_arts: list[tuple[int, dict[str, Any], list[str], list[str], list[str]]] = []
    for art in arts:
        text = f"{art.get('title','')} {art.get('abstract','')}".lower()
        name_match = any(tok in text for tok in search_tokens)
        if not name_match:
            continue
        dev_hits = [t for t in DEV_EXPOSURE_TERMS if t in text]
        ep_hits = [t for t in DNT_ENDPOINT_TERMS if t in text]
        null_hits = [t for t in NULL_OR_CONTRADICTORY_TERMS if t in text]
        score = (2 if dev_hits else 0) + min(len(ep_hits), 3) + (1 if art.get("pmid") else 0)
        if dev_hits or ep_hits:
            relevant_arts.append((score, art, dev_hits, ep_hits, null_hits))

    if not relevant_arts:
        return {
            "sources": "PubMed/EuropePMC (off-topic hits only)",
            "url": arts[0].get("url") or "NONE_FOUND",
            "dev_exp": "UNVERIFIED (retrieved articles lacked chemical-specific developmental DNT context)",
            "endpoints": "NONE_VERIFIED",
            "contradictory": "Retrieved hits were off-topic/acronym collisions (e.g., non-developmental or unrelated model).",
            "woe": "WOE_INSUFFICIENT",
            "proposed": f"RETAIN_{prior_lbl}",
            "summary": f"Retrieved {len(arts)} article(s), but none verified chemical-specific developmental neurotoxicity exposure/endpoints.",
            "rationale": "Off-topic hits do not alter historical classification; retain with WOE_INSUFFICIENT.",
        }

    relevant_arts.sort(key=lambda x: x[0], reverse=True)
    _, best_art, dev_hits, ep_hits, null_hits = relevant_arts[0]
    all_nulls = sorted({nh for _, _, _, _, nhs in relevant_arts for nh in nhs})
    all_eps = sorted({ep for _, _, _, eps, _ in relevant_arts for ep in eps})[:6]
    all_devs = sorted({dv for _, _, dvs, _, _ in relevant_arts for dv in dvs})[:4]

    has_contradiction = bool(all_nulls) and (prior_lbl == "POSITIVE" or (prior_lbl == "NEGATIVE" and bool(all_eps)))
    if len(relevant_arts) >= 2 and all_devs and all_eps and not has_contradiction:
        woe = "WOE_MODERATE"
    elif has_contradiction:
        woe = "WOE_CONTRADICTORY"
    else:
        woe = "WOE_LOW"

    # Reassess prior NEGATIVE only if genuine chemical-exposure DNT signals exist (exclude behavioral assay/dietary terms like sucrose preference)
    assay_false_positives = ("sucrose preference", "saccharin preference", "lactose intolerance", "metabolomic signature", "high-fructose", "maltose")
    has_assay_fp = any(fp in f"{best_art.get('title','')} {best_art.get('abstract','')}".lower() for fp in assay_false_positives)
    proposed = f"RETAIN_{prior_lbl}"
    rationale = "Retrieved chemical-specific abstracts evaluated for developmental exposure & DNT endpoints."
    if prior_lbl == "NEGATIVE" and not has_assay_fp and len(relevant_arts) >= 2 and all_eps and not any(
        t in " ".join(all_nulls) for t in ("no association", "no causal", "no effect", "neuroprotective", "attenuates")
    ):
        proposed = "PROPOSED_AMBIGUOUS"
        woe = "WOE_CONTRADICTORY"
        rationale = "Retrieved DNT abstracts report positive developmental/neurobehavioral signals contradicting historical NEGATIVE label; flagged for team review."

    abs_snip = (best_art.get("abstract") or best_art.get("title") or "").replace("\n", " ").strip()[:220]
    return {
        "sources": "PubMed / EuropePMC (WoE-evaluated)",
        "url": best_art.get("url") or "NONE_FOUND",
        "dev_exp": f"YES ({', '.join(all_devs)})" if all_devs else "PARTIAL",
        "endpoints": ", ".join(all_eps) if all_eps else "General neurodevelopmental",
        "contradictory": f"Null/neuroprotective/mixed signals noted: {', '.join(all_nulls)}" if all_nulls else "None identified in retrieved abstracts.",
        "woe": woe,
        "proposed": proposed,
        "summary": f"Top relevant ({best_art.get('year','')}, PMID:{best_art.get('pmid','')}): {best_art.get('title','')} — {abs_snip}",
        "rationale": rationale,
    }


def main() -> None:
    aud = pd.read_csv(AUDIT_CSV)
    raw_ev = json.loads(RAW_EVIDENCE_JSON.read_text(encoding="utf-8"))
    search_logs = {x["chemical"]: x for x in json.loads(SEARCH_LOG_JSON.read_text(encoding="utf-8"))}

    cols_data: dict[str, list[Any]] = {
        "newly_discovered_sources": [],
        "newly_discovered_direct_url": [],
        "developmental_exposure_verified": [],
        "dnt_endpoints_observed": [],
        "contradictory_evidence": [],
        "woe_category": [],
        "newly_discovered_evidence_summary": [],
        "proposed_dnt_label": [],
        "proposed_change_rationale": [],
        "regulatory_approval_status": [],
        "queries_executed_count": [],
        "unsuccessful_searches": [],
    }

    for _, row in aud.iterrows():
        cname = str(row["normalised_compound"])
        prior_lbl = str(row["dnt_label"])
        ev = raw_ev.get(cname, {})
        slog = search_logs.get(cname, {})
        res = evaluate_articles_woe(cname, prior_lbl, ev)

        cols_data["newly_discovered_sources"].append(res["sources"])
        cols_data["newly_discovered_direct_url"].append(res["url"])
        cols_data["developmental_exposure_verified"].append(res["dev_exp"])
        cols_data["dnt_endpoints_observed"].append(res["endpoints"])
        cols_data["contradictory_evidence"].append(res["contradictory"])
        cols_data["woe_category"].append(res["woe"])
        cols_data["newly_discovered_evidence_summary"].append(res["summary"])
        cols_data["proposed_dnt_label"].append(res["proposed"])
        cols_data["proposed_change_rationale"].append(res["rationale"])
        cols_data["regulatory_approval_status"].append("PENDING_SCIENTIFIC_APPROVAL")
        cols_data["queries_executed_count"].append(len(slog.get("queries", [])))
        unsuc = slog.get("unsuccessful_sources", [])
        cols_data["unsuccessful_searches"].append("; ".join(unsuc) if unsuc else "NONE")

    # Map woe_category cleanly to evidence_strength (NO hit-count logic!)
    woe_to_strength = {
        "WOE_HIGH": "HIGH",
        "WOE_HIGH_NULL": "HIGH",
        "WOE_MODERATE": "MEDIUM",
        "WOE_MODERATE_NAMS_ONLY": "MEDIUM",
        "WOE_CONTRADICTORY": "CONTRADICTORY",
        "WOE_CONTRADICTORY_COI_DISCLOSED": "CONTRADICTORY",
        "WOE_CONTRADICTORY_REGULATORY_REASSESSMENT": "CONTRADICTORY",
        "WOE_CONTRADICTORY_SPECIES_CONCORDANCE": "CONTRADICTORY",
        "WOE_LOW": "LOW",
        "WOE_INSUFFICIENT": "INSUFFICIENT",
    }
    aud["evidence_strength"] = [woe_to_strength.get(w, "INSUFFICIENT") for w in cols_data["woe_category"]]
    for k, v in cols_data.items():
        aud[k] = v
    aud.to_csv(AUDIT_CSV, index=False)

    # Synchronize with data/registry/chemical_dnt_reference_registry.csv & .json (preserving historical labels!)
    if REF_REG_CSV.exists():
        ref_df = pd.read_csv(REF_REG_CSV)
        aud_lookup = {str(r["normalised_compound"]).strip().lower(): r.to_dict() for _, r in aud.iterrows()}
        for col in [
            "woe_category",
            "developmental_exposure_verified",
            "dnt_endpoints_observed",
            "contradictory_evidence",
            "newly_discovered_direct_url",
            "proposed_dnt_label",
            "regulatory_approval_status",
        ]:
            ref_df[col] = ref_df["chemical_name"].map(
                lambda x: aud_lookup.get(str(x).strip().lower(), {}).get(col, "NOT_IN_250_COHORT")
            )
        ref_df.to_csv(REF_REG_CSV, index=False)
        if REF_REG_JSON.exists():
            ref_json = json.loads(REF_REG_JSON.read_text(encoding="utf-8"))
            entries = ref_json.get("entries", ref_json) if isinstance(ref_json, dict) else ref_json
            if isinstance(entries, dict):
                for cname_k, entry in entries.items():
                    ar = aud_lookup.get(str(cname_k).strip().lower())
                    if ar:
                        entry["woe_category"] = ar["woe_category"]
                        entry["contradictory_evidence"] = ar["contradictory_evidence"]
                        entry["newly_discovered_direct_url"] = ar["newly_discovered_direct_url"]
                        entry["proposed_dnt_label"] = ar["proposed_dnt_label"]
                        entry["regulatory_approval_status"] = ar["regulatory_approval_status"]
                REF_REG_JSON.write_text(json.dumps(ref_json, indent=2), encoding="utf-8")

    # Write WoE report MD
    n_proposed = int(aud["proposed_dnt_label"].str.startswith("PROPOSED_").sum())
    woe_counts = aud["woe_category"].value_counts().to_dict()
    prop_df = aud[aud["proposed_dnt_label"].str.startswith("PROPOSED_")]

    md = [
        "# Weight-of-Evidence (WoE) Regulatory & Literature DNT Audit — 115 Chemicals",
        "",
        "**Cohort Scope:** `250` accepted comparisons across `26` datasets (`115` unique chemicals).  ",
        "**Methodology:** Evidence strength and proposed classifications are determined by **Weight-of-Evidence (WoE)** evaluation of developmental exposure, DNT endpoints, model quality, regulatory consensus, contradictory/null studies, and COI disclosures — **never** by raw publication hit counts. Historical `dnt_label` and `label_confidence` are preserved 100% unchanged.",
        "",
        "## 1. WoE Distribution (`115` Chemicals)",
        "",
    ]
    for k, v in sorted(woe_counts.items()):
        md.append(f"- `{k}`: **{v}**")
    md.extend(
        [
            "",
            f"## 2. Proposed Classification Updates (`{n_proposed}` Chemicals, `PENDING_SCIENTIFIC_APPROVAL`)",
            "",
            "| Chemical | Prior Label | Proposed Label | WoE Category | Direct Reference | Contradictory / Key Evidence |",
            "|---|---|---|---|---|---|",
        ]
    )
    for _, r in prop_df.iterrows():
        md.append(
            f"| {r['normalised_compound']} | {r['dnt_label']} | **{r['proposed_dnt_label']}** | `{r['woe_category']}` | {r['newly_discovered_direct_url']} | {str(r['contradictory_evidence'])[:150]} |"
        )
    OUT_MD.write_text("\n".join(md) + "\n", encoding="utf-8")
    print("WoE distribution:", woe_counts)
    print("Proposed updates:", n_proposed, prop_df["proposed_dnt_label"].value_counts().to_dict())


if __name__ == "__main__":
    main()
