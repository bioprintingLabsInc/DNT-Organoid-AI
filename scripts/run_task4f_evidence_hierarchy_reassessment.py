#!/usr/bin/env python3
"""
Task 4F — Consistent Evidence-Hierarchy Reassessment Across All 113 Chemicals.

Hierarchy:
  1. TIER1_REGULATORY: Explicit regulatory DNT determinations (US EPA, EFSA, US FDA, ATSDR, NTP-CERHR, ECHA).
  2. TIER2_BENCHMARK: Authoritative benchmark designations (OECD No. 377, OECD DNT IATA, NTP/NIEHS DNT Library,
     Aschner et al. 2017 PMC5250586 Tables 3-5, Martin et al. 2022 10.1016/j.ntt.2022.107117).
  3. TIER3_PUBLICATION_ONLY: Individual peer-reviewed studies without Tier 1/2 backing.
  4. INSUFFICIENT: Unlabeled chemicals lacking sufficient DNT classification evidence.

Conflicting individual publications are recorded separately in `conflicting_literature_note`
rather than automatically downgrading authoritative Tier 1 or Tier 2 designations.
All proposed changes remain pending research-team approval.
"""
from __future__ import annotations

import json
from pathlib import Path
import pandas as pd

REPO = Path(__file__).resolve().parents[1]
T3_CSV = REPO / "docs/results/scientific_audit/task3_chemical_classification/1_corrected_112_chemical_classification_register.csv"
OUT_DIR = REPO / "docs/results/scientific_audit/task4f_evidence_hierarchy"

CONFLICT_NOTES = {
    "acetaminophen": "Martin et al. (2022) categorized Acetaminophen as 'Not Favorable' (COX-inhibition/metabolite pathways) with conflicting preclinical/epi studies; retained NEGATIVE under Tier 1 FDA/EMA reviews + JAMA 2024 sibling cohort (PMID:38592388) + Aschner 2017 Table 4.",
    "aspirin": "Martin et al. (2022) categorized Aspirin as 'Indeterminate' (COX-1/COX-2 inhibition); retained NEGATIVE under Tier 2 NTP/NIEHS DNT library + Aschner 2017 Table 4.",
    "amoxicillin": "Martin et al. (2022) did not classify as Favorable and emerging gut-brain studies report behavioral shifts; proposed NEGATIVE under Tier 2 Aschner et al. (2017) Table 4.",
    "glyphosate": "Independent academic/epi studies (e.g. PMID:30894343) report neurodevelopmental associations; proposed NEGATIVE under Tier 1 US EPA & EFSA renewal assessments + Tier 2 Aschner 2017 Table 4.",
    "sorbitol": "Not among Martin et al. (2022) 10 Favorable chemicals ('trivial' osmolyte caveat); retained NEGATIVE under Tier 2 Aschner et al. (2017) Table 4.",
    "glycerol": "Upgraded evidence tier to Tier 2 Authoritative Benchmark-Supported (Martin et al. 2022 Favorable + Aschner 2017 Table 4); retained NEGATIVE.",
    "glucosamine": "Upgraded evidence tier to Tier 2 Authoritative Benchmark-Supported (Aschner et al. 2017 Table 4); retained NEGATIVE.",
    "chir99021": "PMID:41980204 (Adv Sci 2026) maps Wnt/GSK3beta NDD pathway perturbation in human fetal NPCs alongside PMC5685528 rescue; proposed AMBIGUOUS (Tier 3).",
}


def main() -> None:
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    df = pd.read_csv(T3_CSV)

    rows = []
    for _, r in df.iterrows():
        ck = str(r["canon_key"])
        cname = str(r["chemical_name"])
        base_cls = str(r["task3_classification"])
        ev_cat = str(r["evidence_category"])

        # Fix Glycerol and Glucosamine benchmark status
        if ck in ("glycerol", "glucosamine"):
            ev_cat = "AUTHORITATIVE_BENCHMARK_SUPPORTED"

        # Determine consistent Task 4F proposed classification
        if ck in ("amoxicillin", "glyphosate"):
            prop_cls = "NEGATIVE"
        elif base_cls == "UNLABELED" and (str(r.get("task3b_proposed_classification")) == "PROPOSED_AMBIGUOUS" or ck == "chir99021"):
            prop_cls = "AMBIGUOUS"
        else:
            prop_cls = base_cls

        tier_map = {
            "REGULATORY_CONFIRMED": "TIER1_REGULATORY",
            "AUTHORITATIVE_BENCHMARK_SUPPORTED": "TIER2_BENCHMARK",
            "WEAK_PROVISIONAL_LITERATURE": "TIER3_PUBLICATION_ONLY",
            "INSUFFICIENT_NO_DNT_EVIDENCE": "INSUFFICIENT",
        }
        tier = "TIER3_PUBLICATION_ONLY" if (base_cls == "UNLABELED" and prop_cls == "AMBIGUOUS") else tier_map[ev_cat]

        rows.append({
            "canon_key": ck,
            "chemical_name": cname,
            "active_comparisons": int(r["active_comparisons"]),
            "dataset_ids": r["dataset_ids"],
            "baseline_classification": base_cls,
            "task4f_proposed_classification": prop_cls,
            "changed_from_baseline": (prop_cls != base_cls),
            "evidence_tier": tier,
            "evidence_category": "WEAK_PROVISIONAL_LITERATURE" if tier == "TIER3_PUBLICATION_ONLY" else ev_cat,
            "verified_references": r["verified_references"],
            "conflicting_literature_note": CONFLICT_NOTES.get(ck, ""),
            "verified_url": r["verified_url"],
            "approval_status": "PENDING_TEAM_APPROVAL",
        })

    # Add 113th chemical: Metformin (GSE164788 + GSE247159)
    rows.append({
        "canon_key": "metformin",
        "chemical_name": "Metformin",
        "active_comparisons": 8,
        "dataset_ids": "GSE164788; GSE247159",
        "baseline_classification": "NOT_IN_BASELINE",
        "task4f_proposed_classification": "NEGATIVE",
        "changed_from_baseline": True,
        "evidence_tier": "TIER2_BENCHMARK",
        "evidence_category": "AUTHORITATIVE_BENCHMARK_SUPPORTED",
        "verified_references": "Martin et al. 2022 (Neurotoxicol Teratol, DOI:10.1016/j.ntt.2022.107117) Favorable DNT-negative reference; clinical pregnancy follow-ups",
        "conflicting_literature_note": "Mechanistic AMPK/oligodendrocyte remyelination activity in injury/aging models noted separately; no adverse developmental neurotoxicity in Martin 2022.",
        "verified_url": "https://doi.org/10.1016/j.ntt.2022.107117",
        "approval_status": "PENDING_TEAM_APPROVAL",
    })

    out_df = pd.DataFrame(rows).sort_values(["task4f_proposed_classification", "evidence_tier", "chemical_name"]).reset_index(drop=True)
    out_df.to_csv(OUT_DIR / "1_task4f_113_chemical_reassessment_register.csv", index=False, encoding="utf-8")

    prop_counts = out_df["task4f_proposed_classification"].value_counts().to_dict()
    prop_comp = out_df.groupby("task4f_proposed_classification")["active_comparisons"].sum().to_dict()
    tier_counts = out_df["evidence_tier"].value_counts().to_dict()

    totals = {
        "total_chemicals": int(len(out_df)),
        "total_comparisons_including_gse164788_and_gse247159_metformin": int(out_df["active_comparisons"].sum()),
        "task4f_proposed_chemical_counts": {k: int(prop_counts.get(k, 0)) for k in ("POSITIVE", "NEGATIVE", "AMBIGUOUS", "UNLABELED")},
        "task4f_proposed_comparison_counts": {k: int(prop_comp.get(k, 0)) for k in ("POSITIVE", "NEGATIVE", "AMBIGUOUS", "UNLABELED")},
        "evidence_tier_counts": {k: int(v) for k, v in tier_counts.items()},
        "changed_from_baseline_count": int(out_df["changed_from_baseline"].sum()),
        "approval_status": "PENDING_TEAM_APPROVAL",
    }
    (OUT_DIR / "2_task4f_totals_and_comparison_counts.json").write_text(json.dumps(totals, indent=2), encoding="utf-8")

    md = f"""# Task 4F — Consistent Evidence-Hierarchy Reassessment (113 Chemicals)

**Status:** All proposed classifications remain **PENDING_TEAM_APPROVAL** (no labels auto-finalized, no training initiated).

## 1. Evidence Hierarchy Applied
1. **Tier 1 (`TIER1_REGULATORY`):** Explicit regulatory agency DNT classifications (US EPA, EFSA, US FDA, ATSDR, NTP-CERHR, ECHA).
2. **Tier 2 (`TIER2_BENCHMARK`):** Authoritative benchmark designations (OECD No. 377, OECD DNT IATA, NTP/NIEHS DNT Library, Aschner et al. 2017 `PMC5250586`, Martin et al. 2022 `10.1016/j.ntt.2022.107117`).
3. **Tier 3 (`TIER3_PUBLICATION_ONLY`):** Individual peer-reviewed studies without Tier 1/2 support.
4. **Conflict Rule:** Conflicting individual literature is recorded in `conflicting_literature_note` rather than automatically downgrading Tier 1 or Tier 2 classifications.

## 2. Updated Proposed Totals (`113` Chemicals)
- **Positive:** `{totals['task4f_proposed_chemical_counts']['POSITIVE']}` chemicals (`{totals['task4f_proposed_comparison_counts']['POSITIVE']}` comparisons)
- **Negative:** `{totals['task4f_proposed_chemical_counts']['NEGATIVE']}` chemicals (`{totals['task4f_proposed_comparison_counts']['NEGATIVE']}` comparisons) — retains `Acetaminophen` (Tier 1 FDA/EMA + JAMA 2024), `Aspirin` (Tier 2 NTP/Aschner), `Sorbitol`, `Glycerol` (Tier 2 Martin 2022 + Aschner), `Glucosamine` (Tier 2 Aschner); restores `Amoxicillin` (Tier 2 Aschner Table 4) and `Glyphosate` (Tier 1 EPA/EFSA + Tier 2 Aschner Table 4); adds `Metformin` (Tier 2 Martin 2022 *Favorable*).
- **Ambiguous:** `{totals['task4f_proposed_chemical_counts']['AMBIGUOUS']}` chemicals (`{totals['task4f_proposed_comparison_counts']['AMBIGUOUS']}` comparisons) — includes `CHIR99021` (`PMID:41980204`) and the `6` preserved Task 3B candidates (`TnBP`, `TEP`, `TBHQ`, `BHT-COOH`, `BHT-quinol`, `GBR 12909`).
- **Unlabeled:** `{totals['task4f_proposed_chemical_counts']['UNLABELED']}` chemicals (`{totals['task4f_proposed_comparison_counts']['UNLABELED']}` comparisons).
"""
    (OUT_DIR / "TASK_4F_EVIDENCE_HIERARCHY_REPORT.md").write_text(md, encoding="utf-8")
    print("Generated Task 4F deliverables:")
    print(json.dumps(totals, indent=2))


if __name__ == "__main__":
    main()
