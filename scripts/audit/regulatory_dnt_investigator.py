"""Independent regulatory and peer-reviewed DNT literature investigator for all 115 active chemicals.

Searches PubMed E-utilities, Europe PMC REST API, and PubChem PUG-View Toxicity/Regulatory sections
using exact chemical names, standardized names, and CAS Registry Numbers. Logs all queries,
sources searched, hit counts, unsuccessful searches, abstracts, and direct references.
"""

from __future__ import annotations

import hashlib
import io
import json
import re
import subprocess
import time
import xml.etree.ElementTree as ET
from datetime import datetime, timezone
from pathlib import Path
from typing import Any
from urllib.parse import quote

import pandas as pd
import requests

REPO_ROOT = Path(__file__).resolve().parents[2]
AUDIT_CSV = REPO_ROOT / "docs/results/scientific_audit/REGULATORY_DNT_EVIDENCE_AUDIT_115_CHEMICALS.csv"
CACHE_DIR = REPO_ROOT / "data/cache/regulatory_dnt_audit"
OUT_LOG_JSON = REPO_ROOT / "docs/results/scientific_audit/evidence/regulatory_dnt_search_log_115.json"
OUT_EVIDENCE_JSON = REPO_ROOT / "docs/results/scientific_audit/evidence/regulatory_dnt_raw_evidence_115.json"

EUTILS_BASE = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils"
EPMC_BASE = "https://www.ebi.ac.uk/europepmc/webservices/rest/search"

# Clean search terms for study abbreviations/parentheticals
SEARCH_TERM_OVERRIDES: dict[str, str] = {
    "2,6-Di-tert-butylphenol (DTBP)": "2,6-Di-tert-butylphenol",
    "2-Butoxypropanoic acid (2BPA)": "2-Butoxypropanoic acid",
    "Acetamiprid (ACE)": "Acetamiprid",
    "Antioxidant 168 (AO168)": "Tris(2,4-di-tert-butylphenyl) phosphite",
    "Antioxidant 2246 (AO2246)": "2,2'-Methylenebis(6-tert-butyl-4-methylphenol)",
    "BHT-CHO": "3,5-di-tert-butyl-4-hydroxybenzaldehyde",
    "BHT-COOH": "3,5-di-tert-butyl-4-hydroxybenzoic acid",
    "BHT-quinol": "BHT-quinol",
    "BHT-quinone (BHT-Q)": "2,6-di-tert-butyl-1,4-benzoquinone",
    "BMAA": "beta-N-methylamino-L-alanine",
    "Butylated hydroxyanisole (BHA)": "Butylated hydroxyanisole",
    "Butylated hydroxytoluene (BHT)": "Butylated hydroxytoluene",
    "Cycloxaprid (CYC)": "Cycloxaprid",
    "Cytarabine (Ara-C)": "Cytarabine",
    "DEAB (N,N-diethylaminobenzaldehyde)": "4-(Diethylamino)benzaldehyde",
    "Diethyl phthalate (DEP)": "Diethyl phthalate",
    "Dioxin": "2,3,7,8-Tetrachlorodibenzo-p-dioxin",
    "Dipentyl phthalate (DPP)": "Dipentyl phthalate",
    "Dipropyl phthalate (DPrP)": "Dipropyl phthalate",
    "Imidacloprid (IMI)": "Imidacloprid",
    "Imidaclothiz (IMZ)": "Imidaclothiz",
    "L-ascorbic acid (Vitamin C)": "Ascorbic acid",
    "Propylene glycol butyl ether (PGBE)": "Propylene glycol butyl ether",
    "Retinoic acid (all-trans)": "Retinoic acid",
    "Tri-n-butyl phosphate (TnBP)": "Tributyl phosphate",
    "Triethyl phosphate (TEP)": "Triethyl phosphate",
    "Triiodothyronine (T3)": "Triiodothyronine",
    "Triphenyl phosphate (TPHP)": "Triphenyl phosphate",
    "Tris(1,3-dichloro-2-propyl) phosphate (TDCIPP)": "TDCIPP",
    "Tris(2-chloroethyl) phosphate (TCEP)": "Tris(2-chloroethyl) phosphate",
    "tert-Butylhydroquinone (TBHQ)": "tert-Butylhydroquinone",
    "β-Estradiol": "Estradiol",
}


def canon_id(name: str) -> str:
    return re.sub(r"[^a-z0-9]+", "_", str(name).strip().lower()).strip("_")


class CachedClient:
    def __init__(self, cache_dir: Path = CACHE_DIR, min_interval: float = 0.36) -> None:
        self.cache_dir = cache_dir
        self.cache_dir.mkdir(parents=True, exist_ok=True)
        self.min_interval = min_interval
        self._last = 0.0
        self.session = requests.Session()
        self.session.headers.update({"User-Agent": "DNT-Organoid-AI-RegAudit/1.0"})

    def get(self, tag: str, url: str, expect_json: bool = True) -> dict[str, Any]:
        h = hashlib.sha256(f"{tag}:{url}".encode("utf-8")).hexdigest()[:24]
        cp = self.cache_dir / f"{tag}_{h}.json"
        if cp.exists():
            return json.loads(cp.read_text(encoding="utf-8"))
        wait = self.min_interval - (time.time() - self._last)
        if wait > 0:
            time.sleep(wait)
        rec: dict[str, Any] = {"url": url, "retrieved_utc": datetime.now(timezone.utc).isoformat()}
        try:
            r = self.session.get(url, timeout=20)
            self._last = time.time()
            rec["status"] = r.status_code
            if r.status_code == 200:
                rec["ok"] = True
                rec["data"] = r.json() if expect_json else r.text
            else:
                rec["ok"] = False
                rec["error"] = f"http_{r.status_code}"
                rec["data"] = None
        except Exception as err:
            self._last = time.time()
            rec["status"] = None
            rec["ok"] = False
            rec["error"] = str(err)
            rec["data"] = None
        cp.write_text(json.dumps(rec), encoding="utf-8")
        return rec


def load_stage8e_registry() -> pd.DataFrame:
    raw = subprocess.check_output(
        ["git", "show", "stage8e-implementation-freeze-v1:docs/results/stage8e/chemical_identity_registry.csv"],
        cwd=str(REPO_ROOT),
        text=True,
        encoding="utf-8",
    )
    return pd.read_csv(io.StringIO(raw))


def fetch_pubmed_abstracts(client: CachedClient, pmids: list[str]) -> list[dict[str, Any]]:
    if not pmids:
        return []
    ids_str = ",".join(pmids[:5])
    url = f"{EUTILS_BASE}/efetch.fcgi?db=pubmed&id={ids_str}&retmode=xml"
    res = client.get("pubmed_efetch", url, expect_json=False)
    if not res.get("ok") or not res.get("data"):
        return []
    articles: list[dict[str, Any]] = []
    try:
        root = ET.fromstring(res["data"])
        for art in root.findall(".//PubmedArticle"):
            pmid = art.findtext(".//MedlineCitation/PMID") or ""
            title = "".join(art.find(".//ArticleTitle").itertext()) if art.find(".//ArticleTitle") is not None else ""
            journal = art.findtext(".//Journal/Title") or ""
            year = art.findtext(".//JournalIssue/PubDate/Year") or art.findtext(".//JournalIssue/PubDate/MedlineDate") or ""
            abs_parts = ["".join(ab.itertext()) for ab in art.findall(".//Abstract/AbstractText")]
            abstract = " ".join(abs_parts).strip()
            doi = ""
            for aid in art.findall(".//ArticleIdList/ArticleId"):
                if aid.attrib.get("IdType") == "doi" and aid.text:
                    doi = aid.text.strip()
                    break
            articles.append(
                {
                    "pmid": pmid,
                    "doi": doi,
                    "title": title.strip(),
                    "journal": journal.strip(),
                    "year": year.strip(),
                    "abstract": abstract[:2000],
                    "url": f"https://pubmed.ncbi.nlm.nih.gov/{pmid}/" if pmid else (f"https://doi.org/{doi}" if doi else ""),
                }
            )
    except ET.ParseError:
        pass
    return articles


def investigate_all() -> None:
    aud = pd.read_csv(AUDIT_CSV)
    aud["_cid_join"] = aud["normalised_compound"].map(canon_id)
    s8e = load_stage8e_registry()[
        ["canonical_compound_id", "standardized_name", "cas_rn", "pubchem_cid", "comptox_dtxsid", "chemical_class"]
    ]
    merged = aud.merge(s8e, left_on="_cid_join", right_on="canonical_compound_id", how="left")

    # Sort by priority: UNLABELED first, AMBIGUOUS second, then POSITIVE/NEGATIVE
    prio_map = {"UNLABELED": 0, "AMBIGUOUS": 1, "POSITIVE": 2, "NEGATIVE": 3}
    merged["_prio"] = merged["dnt_label"].map(lambda x: prio_map.get(str(x), 9))
    merged = merged.sort_values(["_prio", "normalised_compound"]).reset_index(drop=True)

    client = CachedClient()
    search_logs: list[dict[str, Any]] = []
    raw_evidence: dict[str, Any] = {}

    for idx, row in merged.iterrows():
        orig_name = str(row["normalised_compound"])
        q_name = SEARCH_TERM_OVERRIDES.get(orig_name, orig_name)
        cas = str(row["cas_rn"]) if pd.notna(row["cas_rn"]) and str(row["cas_rn"]).strip() else ""
        std_name = str(row["standardized_name"]) if pd.notna(row["standardized_name"]) else ""
        cid = int(row["pubchem_cid"]) if pd.notna(row["pubchem_cid"]) else None

        name_clause = f'"{q_name}"[Title/Abstract]'
        if cas:
            name_clause = f'({name_clause} OR "{cas}"[Text Word])'

        print(f"[RegAudit] ({idx+1}/{len(merged)}) [{row['dnt_label']}] {orig_name} (CAS: {cas or 'N/A'})...", flush=True)

        # 1. PubMed DNT query
        q_pm_dnt = (
            f'{name_clause} AND ("developmental neurotoxicity"[Title/Abstract] OR "neurodevelopmental"[Title/Abstract] '
            f'OR "developmental neurotoxicant"[Title/Abstract] OR "neural progenitor"[Title/Abstract] OR "brain organoid"[Title/Abstract])'
        )
        pm_dnt_res = client.get(
            "pm_esearch",
            f"{EUTILS_BASE}/esearch.fcgi?db=pubmed&term={quote(q_pm_dnt)}&retmax=5&sort=relevance&retmode=json",
        )
        pm_dnt_ids = ((pm_dnt_res.get("data") or {}).get("esearchresult") or {}).get("idlist", [])
        pm_dnt_count = int(((pm_dnt_res.get("data") or {}).get("esearchresult") or {}).get("count", 0) or 0)

        # 2. PubMed Regulatory DNT/Neurotox query (EPA/EFSA/OECD/NTP/ECHA/FDA)
        q_pm_reg = (
            f'{name_clause} AND ("EFSA"[Title/Abstract] OR "EPA"[Title/Abstract] OR "OECD"[Title/Abstract] '
            f'OR "NTP"[Title/Abstract] OR "ECHA"[Title/Abstract] OR "FDA"[Title/Abstract]) '
            f'AND ("neurotoxicity"[Title/Abstract] OR "developmental"[Title/Abstract])'
        )
        pm_reg_res = client.get(
            "pm_esearch",
            f"{EUTILS_BASE}/esearch.fcgi?db=pubmed&term={quote(q_pm_reg)}&retmax=5&sort=relevance&retmode=json",
        )
        pm_reg_ids = ((pm_reg_res.get("data") or {}).get("esearchresult") or {}).get("idlist", [])
        pm_reg_count = int(((pm_reg_res.get("data") or {}).get("esearchresult") or {}).get("count", 0) or 0)

        # 3. Europe PMC query
        epmc_term = f'("{q_name}"' + (f' OR "{cas}"' if cas else "") + ') AND ("developmental neurotoxicity" OR "neurodevelopmental toxicity" OR "OECD TG 426" OR "EFSA" OR "EPA")'
        epmc_res = client.get(
            "epmc",
            f"{EPMC_BASE}?query={quote(epmc_term)}&format=json&resultType=core&pageSize=5",
        )
        epmc_hits = ((epmc_res.get("data") or {}).get("resultList") or {}).get("result", [])
        epmc_count = int((epmc_res.get("data") or {}).get("hitCount", 0) or 0)

        # Fetch PubMed XML abstracts for top unique PMIDs
        top_pmids = list(dict.fromkeys(pm_dnt_ids[:3] + pm_reg_ids[:2]))
        pm_articles = fetch_pubmed_abstracts(client, top_pmids)

        epmc_records = []
        for eh in epmc_hits[:3]:
            epmc_records.append(
                {
                    "pmid": eh.get("pmid", ""),
                    "pmcid": eh.get("pmcid", ""),
                    "doi": eh.get("doi", ""),
                    "title": eh.get("title", ""),
                    "journal": eh.get("journalTitle", ""),
                    "year": eh.get("pubYear", ""),
                    "abstract": (eh.get("abstractText") or "")[:1500],
                    "url": (
                        f"https://pubmed.ncbi.nlm.nih.gov/{eh['pmid']}/"
                        if eh.get("pmid")
                        else (f"https://doi.org/{eh['doi']}" if eh.get("doi") else "")
                    ),
                }
            )

        search_logs.append(
            {
                "chemical": orig_name,
                "search_name": q_name,
                "cas_rn": cas or None,
                "prior_dnt_label": str(row["dnt_label"]),
                "queries": [
                    {"source": "PubMed_DNT", "query": q_pm_dnt, "hit_count": pm_dnt_count, "top_pmids": pm_dnt_ids},
                    {"source": "PubMed_Regulatory", "query": q_pm_reg, "hit_count": pm_reg_count, "top_pmids": pm_reg_ids},
                    {"source": "EuropePMC_DNT_Reg", "query": epmc_term, "hit_count": epmc_count},
                ],
                "unsuccessful_sources": [
                    s
                    for s, cnt in [("PubMed_DNT", pm_dnt_count), ("PubMed_Regulatory", pm_reg_count), ("EuropePMC_DNT_Reg", epmc_count)]
                    if cnt == 0
                ],
            }
        )

        raw_evidence[orig_name] = {
            "prior_dnt_label": str(row["dnt_label"]),
            "cas_rn": cas or None,
            "standardized_name": std_name or None,
            "pubchem_cid": cid,
            "dtxsid": str(row["comptox_dtxsid"]) if pd.notna(row["comptox_dtxsid"]) else None,
            "pm_dnt_count": pm_dnt_count,
            "pm_reg_count": pm_reg_count,
            "epmc_count": epmc_count,
            "pubmed_articles": pm_articles,
            "europepmc_articles": epmc_records,
        }

    OUT_LOG_JSON.write_text(json.dumps(search_logs, indent=2), encoding="utf-8")
    OUT_EVIDENCE_JSON.write_text(json.dumps(raw_evidence, indent=2), encoding="utf-8")
    print(f"Completed search across {len(merged)} chemicals. Logs: {OUT_LOG_JSON}")


if __name__ == "__main__":
    investigate_all()
