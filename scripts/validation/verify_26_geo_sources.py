"""Verify all 26 historical datasets directly against live NCBI GEO SOFT records and local supplementary files.

Requires a non-empty pipeline sample set (`len(pipe_samples) > 0`) before granting PASS,
and maps legacy non-GSM sample identifiers (`GSE232218` `Sample_3901-AT-*`, `GSE166297` sample titles)
directly to live GEO GSM accessions via `!Sample_title` / `!Sample_description`.
"""

import json
from pathlib import Path
import urllib.request

import pandas as pd

RUNS = [
    ("GSE232218", "RUN_20261129_182654_GSE232218_3bf07923"),
    ("GSE166297", "RUN_20261130_003542_GSE166297_dc34efac"),
    ("GSE335920", "RUN_20261130_073716_GSE335920_21ee6bf8"),
    ("GSE274212", "RUN_20261130_175615_GSE274212_a7c7914e"),
    ("GSE262517", "RUN_20261130_180441_GSE262517_9c7bc017"),
    ("GSE157676", "RUN_20261130_200449_GSE157676_1fedf333"),
    ("GSE232669", "RUN_20261201_163906_GSE232669_d99c3eae"),
    ("GSE324518", "RUN_20261201_165827_GSE324518_5f08fb57"),
    ("GSE315127", "RUN_20261201_171200_GSE315127_d926c7cd"),
    ("GSE234766", "RUN_20261201_175845_GSE234766_bf7087a4"),
    ("GSE234767", "RUN_20261201_180953_GSE234767_c7be6e34"),
    ("GSE348515", "RUN_20261201_183130_GSE348515_4fbbc616"),
    ("GSE275931", "RUN_20261201_192039_GSE275931_49f470c7"),
    ("GSE304103", "RUN_20261201_192631_GSE304103_f42cdbf0"),
    ("GSE171566", "RUN_20261201_203912_GSE171566_de1bd9b3"),
    ("GSE213302", "RUN_20261201_233112_GSE213302_5abf5d17"),
    ("GSE187006", "RUN_20261202_194608_GSE187006_c8656104"),
    ("GSE186814", "RUN_20261202_195310_GSE186814_9af277e3"),
    ("GSE286054", "RUN_20261202_200500_GSE286054_c340049f"),
    ("GSE316010", "RUN_20261202_201508_GSE316010_7618951e"),
    ("GSE252522", "RUN_20261202_205117_GSE252522_62f3bd64"),
    ("GSE241071", "RUN_20261202_205454_GSE241071_3c9ce432"),
    ("GSE222509", "RUN_20261202_210500_GSE222509_ee5690c5"),
    ("GSE63935", "RUN_20261202_213655_GSE63935_9e2bbdec"),
    ("GSE294524", "RUN_20261204_214522_GSE294524_0abf6924"),
    ("GSE129241", "RUN_20261204_214650_GSE129241_28d28990"),
]


def _fetch_geo_gsm_map(gse: str) -> dict[str, dict[str, str]]:
    """Fetch GSM -> {title, description} from live NCBI GEO SOFT (targ=gsm)."""
    url = f"https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc={gse}&targ=gsm&form=text&view=quick"
    req = urllib.request.Request(url, headers={"User-Agent": "DNT-Organoid-AI-Audit/1.0"})
    text = urllib.request.urlopen(req, timeout=25).read().decode("utf-8", errors="replace")
    gsm_map: dict[str, dict[str, str]] = {}
    cur_gsm = None
    cur_title = ""
    cur_desc = ""
    for line in text.splitlines():
        if line.startswith("^SAMPLE = "):
            if cur_gsm:
                gsm_map[cur_gsm] = {"title": cur_title, "description": cur_desc}
            cur_gsm = line.split("=", 1)[1].strip()
            cur_title = ""
            cur_desc = ""
        elif line.startswith("!Sample_title = "):
            cur_title = line.split("=", 1)[1].strip()
        elif line.startswith("!Sample_geo_accession = ") and not cur_gsm:
            cur_gsm = line.split("=", 1)[1].strip()
        elif line.startswith("!Sample_description = "):
            desc_val = line.split("=", 1)[1].strip()
            cur_desc = f"{cur_desc}; {desc_val}".strip("; ")
    if cur_gsm:
        gsm_map[cur_gsm] = {"title": cur_title, "description": cur_desc}
    return gsm_map


records = []
for gse, run_id in RUNS:
    url = f"https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc={gse}&targ=self&form=text&view=quick"
    req = urllib.request.Request(url, headers={"User-Agent": "DNT-Organoid-AI-Audit/1.0"})
    text = urllib.request.urlopen(req, timeout=20).read().decode("utf-8", errors="replace")
    title = ""
    pmids = []
    geo_gsms = set()
    supp_files = []
    organisms = set()
    for line in text.splitlines():
        if line.startswith("!Series_title = "):
            title = line.split("=", 1)[1].strip()
        elif line.startswith("!Series_pubmed_id = "):
            pmids.append(line.split("=", 1)[1].strip())
        elif line.startswith("!Series_sample_id = "):
            geo_gsms.add(line.split("=", 1)[1].strip())
        elif line.startswith("!Series_supplementary_file = "):
            supp_files.append(Path(line.split("=", 1)[1].strip()).name)
        elif line.startswith("!Series_sample_organism = "):
            organisms.add(line.split("=", 1)[1].strip())

    cm_p = Path("outputs/runs") / run_id / "canonical_metadata.json"
    if not cm_p.is_file():
        cm_p = Path("data/metadata") / f"{gse}_canonical_metadata.json"
    cm = json.loads(cm_p.read_text(encoding="utf-8")) if cm_p.is_file() else {}
    cm_gsms = {s["sample_id"] for s in cm.get("samples", []) if str(s.get("sample_id", "")).startswith("GSM")}

    resolved_gsms = set(cm_gsms)
    sample_id_source = "canonical_metadata_gsm"
    unmatched_legacy_ids: list[str] = []

    if not resolved_gsms:
        de_csv = Path("outputs/runs") / run_id / "deseq2_results.csv"
        if de_csv.is_file():
            de_df = pd.read_csv(de_csv, usecols=["treatment_gsm_ids", "control_gsm_ids"]).drop_duplicates()
            legacy_ids = set()
            for col in ("treatment_gsm_ids", "control_gsm_ids"):
                for v in de_df[col].dropna():
                    legacy_ids.update(s.strip() for s in str(v).split(";") if s.strip())
            gsm_info = _fetch_geo_gsm_map(gse)
            for lid in sorted(legacy_ids):
                if lid in geo_gsms:
                    resolved_gsms.add(lid)
                    continue
                found = [
                    gsm for gsm, info in gsm_info.items()
                    if lid == info["title"] or lid in info["description"].split("; ")
                ]
                if found:
                    resolved_gsms.update(found)
                else:
                    unmatched_legacy_ids.append(lid)
            sample_id_source = "deseq2_results_legacy_ids_resolved_to_geo_gsm"

    raw_dir = Path("data/raw") / gse
    local_raw = sorted(p.name for p in raw_dir.iterdir()) if raw_dir.is_dir() else []
    supp_match = any(sf in local_raw or any(sf.split(".")[0] in lr for lr in local_raw) for sf in supp_files)
    # Require non-empty resolved GSM set before granting PASS
    gsm_subset_ok = bool(resolved_gsms) and (len(unmatched_legacy_ids) == 0) and resolved_gsms.issubset(geo_gsms)

    records.append({
        "dataset_id": gse,
        "geo_title": title[:80],
        "pubmed_ids": pmids,
        "organisms": sorted(organisms),
        "geo_total_samples": len(geo_gsms),
        "pipeline_gsm_samples": len(resolved_gsms),
        "sample_id_source": sample_id_source,
        "unmatched_sample_ids": unmatched_legacy_ids,
        "all_pipeline_gsms_in_geo": gsm_subset_ok,
        "geo_supp_files": supp_files,
        "local_raw_files": local_raw,
        "local_brief_or_manifest": any("brief" in x or "manifest" in x for x in local_raw),
        "supp_matched_locally": supp_match,
    })
    print(f"{gse}: geo_N={len(geo_gsms)} pipe_GSM={len(resolved_gsms)} ({sample_id_source}) ok={gsm_subset_ok} supp_match={supp_match}")

out_p = Path("docs/results/scientific_audit/evidence/geo_source_verification_26.json")
out_p.write_text(json.dumps(records, indent=2), encoding="utf-8")
assert all(r["pipeline_gsm_samples"] > 0 and r["all_pipeline_gsms_in_geo"] for r in records)
print("Verified", len(records), "datasets against live NCBI GEO with non-empty GSM sets.")
