"""Fetch and cache authoritative DNT AOPs from OECD AOP-Wiki (https://aopwiki.org/)."""

from __future__ import annotations

import json
import urllib.request
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[1]
CACHE_DIR = REPO_ROOT / "data" / "cache" / "aop" / "raw_aopwiki"

DNT_AOP_IDS = [
    3,    # Mitochondrial complex I inhibition -> parkinsonian motor deficits
    12,   # Chronic binding of antagonist to NMDARs -> neurodegeneration -> learning/memory
    13,   # Chronic binding of antagonist to NMDARs -> impairment of learning and memory (OECD endorsed)
    17,   # Binding of electrophilic chemicals to SH(thiol)-group of proteins and/or to seleno-proteins -> neurotoxicity (OECD endorsed)
    42,   # Inhibition of Thyroperoxidase and Subsequent Adverse Neurodevelopmental Outcomes in Mammals (OECD endorsed)
    48,   # Binding of agonists to ionotropic glutamate receptors -> excitotoxicity -> learning/memory
    54,   # Inhibition of Na+/I- symporter (NIS) leads to learning and memory impairment (OECD endorsed)
    77,   # Nicotinic acetylcholine receptor activation -> abnormal neural network
    78,   # Nicotinic acetylcholine receptor activation -> abnormal role in development
    134,  # Sodium iodide symporter (NIS) inhibition and subsequent adverse neurodevelopmental outcomes
    152,  # Interference with thyroid serum binding protein transthyretin and subsequent adverse human neurodevelopmental toxicity
    260,  # CYP2E1 activation and formation of protein adducts -> neurodegeneration
    281,  # Acetylcholinesterase Inhibition Leading to Neurodegeneration
    300,  # Thyroid Receptor Antagonism and Subsequent Adverse Neurodevelopmental Outcomes
    396,  # Deposition of energy leading to population decline via DNA strand breaks and altered neurodevelopment
    405,  # Organo-tin / Neuroinflammation / Microglial activation
    442,  # Loss of neuronal network function / synaptogenesis
]


def fetch_json(url: str) -> dict:
    req = urllib.request.Request(url, headers={"User-Agent": "DNT-Organoid-AI/1.0"})
    with urllib.request.urlopen(req, timeout=20) as resp:
        return json.loads(resp.read().decode("utf-8"))


def main() -> None:
    CACHE_DIR.mkdir(parents=True, exist_ok=True)
    summary = []
    event_ids = set()
    for aid in DNT_AOP_IDS:
        out_path = CACHE_DIR / f"aop_{aid}.json"
        if out_path.exists():
            data = json.loads(out_path.read_text(encoding="utf-8"))
        else:
            data = fetch_json(f"https://aopwiki.org/aops/{aid}.json")
            out_path.write_text(json.dumps(data, indent=2), encoding="utf-8")
        for key in ("aop_mies", "aop_kes", "aop_aos"):
            for item in data.get(key, []):
                if "event_id" in item:
                    event_ids.add(int(item["event_id"]))
        summary.append(
            {
                "aop_id": data.get("id"),
                "title": data.get("title"),
                "short_name": data.get("short_name"),
                "mies": len(data.get("aop_mies", [])),
                "kes": len(data.get("aop_kes", [])),
                "aos": len(data.get("aop_aos", [])),
                "kers": len(data.get("relationships", [])),
                "updated_at": data.get("updated_at"),
            }
        )
        print(f"AOP:{aid} | MIE={summary[-1]['mies']} KE={summary[-1]['kes']} AO={summary[-1]['aos']} KER={summary[-1]['kers']} | {summary[-1]['title'][:75]}")

    print(f"Fetching {len(event_ids)} unique AOP-Wiki events...")
    events_dir = CACHE_DIR / "events"
    events_dir.mkdir(parents=True, exist_ok=True)
    for eid in sorted(event_ids):
        ev_path = events_dir / f"event_{eid}.json"
        if not ev_path.exists():
            try:
                ev_data = fetch_json(f"https://aopwiki.org/events/{eid}.json")
                ev_path.write_text(json.dumps(ev_data, indent=2), encoding="utf-8")
            except Exception as exc:
                print(f"  WARN event {eid}: {exc}")
    print("Done caching AOP-Wiki JSONs.")


if __name__ == "__main__":
    main()
