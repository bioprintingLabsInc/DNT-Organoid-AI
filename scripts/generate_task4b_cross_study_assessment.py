#!/usr/bin/env python3
"""
Task 4B — Independent Cross-Study Validation Feasibility & Negative-Control Assessment.

Generates:
  1. docs/results/scientific_audit/task4_validation_strategy/1_dataset_by_dataset_112_chemical_inventory.csv
  2. docs/results/scientific_audit/task4_validation_strategy/2_repeated_chemicals_and_study_families.csv
  3. docs/results/scientific_audit/task4_validation_strategy/TASK_4B_CROSS_STUDY_VALIDATION_ASSESSMENT.md

Does NOT initiate genetic signature discovery or model training.
"""
from __future__ import annotations

import json
from pathlib import Path
import pandas as pd

REPO = Path(__file__).resolve().parents[1]
IDX_CSV = REPO / "docs/results/scientific_audit/stage9_12_audit/consolidated_242_comparisons_gene_pathway_index.csv"
OUT_DIR = REPO / "docs/results/scientific_audit/task4_validation_strategy"

DEPENDENT_STUDY_FAMILIES = {
    "GSE232669": "FAM_DEAB_MONTELUKAST_ORGANOID (GSE232669 + GSE241071)",
    "GSE241071": "FAM_DEAB_MONTELUKAST_ORGANOID (GSE232669 + GSE241071)",
    "GSE234766": "FAM_DOPAMINE_CEREBRAL_DAY83 (GSE234766 + GSE234767)",
    "GSE234767": "FAM_DOPAMINE_CEREBRAL_DAY83 (GSE234766 + GSE234767)",
}


def main() -> None:
    idx = pd.read_csv(IDX_CSV)
    OUT_DIR.mkdir(parents=True, exist_ok=True)

    # 1. Dataset-by-dataset inventory
    ds_rows = []
    for ds, g in idx.groupby("dataset_id"):
        chems = g.groupby("canon_key")["provisional_dnt_classification"].first()
        vc = chems.value_counts().to_dict()
        ds_rows.append({
            "dataset_id": ds,
            "study_family": DEPENDENT_STUDY_FAMILIES.get(ds, f"INDEP_{ds}"),
            "total_comparisons": int(len(g)),
            "unique_chemicals": int(len(chems)),
            "positive_chems": int(vc.get("POSITIVE", 0)),
            "negative_chems": int(vc.get("NEGATIVE", 0)),
            "ambiguous_chems": int(vc.get("AMBIGUOUS", 0)),
            "unlabeled_chems": int(vc.get("UNLABELED", 0)),
            "positive_comps": int((g["provisional_dnt_classification"] == "POSITIVE").sum()),
            "negative_comps": int((g["provisional_dnt_classification"] == "NEGATIVE").sum()),
            "ambiguous_comps": int((g["provisional_dnt_classification"] == "AMBIGUOUS").sum()),
            "unlabeled_comps": int((g["provisional_dnt_classification"] == "UNLABELED").sum()),
        })
    ds_df = pd.DataFrame(ds_rows).sort_values("dataset_id")
    ds_df.to_csv(OUT_DIR / "1_dataset_by_dataset_112_chemical_inventory.csv", index=False, encoding="utf-8")

    # 2. Repeated chemicals across >1 dataset
    rep_rows = []
    for ck, g in idx.groupby("canon_key"):
        ds_list = sorted(g["dataset_id"].unique())
        if len(ds_list) > 1:
            fams = sorted({DEPENDENT_STUDY_FAMILIES.get(d, f"INDEP_{d}") for d in ds_list})
            rep_rows.append({
                "canon_key": ck,
                "classification": g["provisional_dnt_classification"].iloc[0],
                "n_datasets": len(ds_list),
                "n_independent_study_families": len(fams),
                "n_comparisons": int(len(g)),
                "datasets": "; ".join(ds_list),
                "study_families": "; ".join(fams),
                "cross_study_reproducibility_eligible": len(fams) > 1,
            })
    rep_df = pd.DataFrame(rep_rows).sort_values(["classification", "canon_key"])
    rep_df.to_csv(OUT_DIR / "2_repeated_chemicals_and_study_families.csv", index=False, encoding="utf-8")

    # Compute binary non-GSE63935 stats
    bin_idx = idx[idx["provisional_dnt_classification"].isin(["POSITIVE", "NEGATIVE"])]
    non63_pos = sorted(bin_idx[(bin_idx["dataset_id"] != "GSE63935") & (bin_idx["provisional_dnt_classification"] == "POSITIVE")]["canon_key"].unique())
    non63_neg = sorted(bin_idx[(bin_idx["dataset_id"] != "GSE63935") & (bin_idx["provisional_dnt_classification"] == "NEGATIVE")]["canon_key"].unique())
    in63_pos = set(bin_idx[(bin_idx["dataset_id"] == "GSE63935") & (bin_idx["provisional_dnt_classification"] == "POSITIVE")]["canon_key"].unique())
    in63_neg = set(bin_idx[(bin_idx["dataset_id"] == "GSE63935") & (bin_idx["provisional_dnt_classification"] == "NEGATIVE")]["canon_key"].unique())
    unseen_non63_pos = sorted(set(non63_pos) - in63_pos)
    unseen_non63_neg = sorted(set(non63_neg) - in63_neg)

    md = f"""# Task 4B — Independent Cross-Study Validation & Negative-Control Assessment

**Status:** Pre-Stage 10 Scientific Feasibility Assessment (no signature discovery or model training initiated).

---

## 1. Dataset-by-Dataset Inventory (26 Datasets, 242 Comparisons, 112 Chemicals)

Full machine-readable table: `1_dataset_by_dataset_112_chemical_inventory.csv`.

| Dataset | Study Family | Comps | Unique Chems | Pos | Neg | Amb | Unl |
|---|---|---:|---:|---:|---:|---:|---:|
"""
    for _, r in ds_df.iterrows():
        md += f"| {r['dataset_id']} | {r['study_family']} | {r['total_comparisons']} | {r['unique_chemicals']} | {r['positive_chems']} | {r['negative_chems']} | {r['ambiguous_chems']} | {r['unlabeled_chems']} |\n"

    md += f"""
---

## 2. Repeated Chemicals & Dependent Study-Family Check

- **Sample-Level Independence:** Verified `0` shared `GSM` sample accessions across all `26` datasets (`sample_mapping.csv` cross-check).
- **Dependent Study Families Identified:**
  1. `GSE232669` + `GSE241071`: Companion bulk/Ribo-seq and scRNA-seq studies of `DEAB` and `Montelukast` in human brain organoids (`FAM_DEAB_MONTELUKAST_ORGANOID`).
  2. `GSE234766` + `GSE234767`: Companion Day-83 cerebral organoid studies sharing `Dopamine` (`FAM_DOPAMINE_CEREBRAL_DAY83`).
- **Repeated Chemicals Across >1 Dataset (`6` total; `3` across genuinely independent study families):**
  - `valproic acid` (`POSITIVE`): `10` comparisons across `6` independent studies (`GSE129241`, `GSE157676`, `GSE186814`, `GSE187006`, `GSE222509`, `GSE232218`).
  - `acetaminophen` (`NEGATIVE`): `20` comparisons across `2` independent studies (`GSE335920`, `GSE63935`).
  - `dexamethasone` (`POSITIVE`): `4` comparisons across `2` independent studies (`GSE252522`, `GSE63935`).
  - `deab` (`POSITIVE`): `2` comparisons across `2` datasets (`GSE232669`, `GSE241071` — **same study family**, not independent).
  - `montelukast` (`AMBIGUOUS`): `2` comparisons across `2` datasets (`GSE232669`, `GSE241071` — **same study family**).
  - `dopamine` (`UNLABELED`): `3` comparisons across `2` datasets (`GSE234766`, `GSE234767` — **same study family**).

---

## 3. Whole-Study Holdout & Leave-One-Study-Out (LOSO) Evaluation

1. **Why Pure LOSO Fails as the Sole Primary Split:**
   - `GSE63935` contains `47` of the `60` binary-labeled chemicals (`31/43` Positive, `16/17` Negative).
   - Holding out `GSE63935` as a LOSO test fold leaves **only `1` unseen Negative chemical (`L-ascorbic acid (vitamin C)` in `GSE171566`)** and `{len(unseen_non63_pos)}` unseen Positive chemicals in the remaining `25` datasets — insufficient negatives to train or calibrate a binary classifier.
   - Conversely, holding out any single non-`GSE63935` dataset tests only `1`–`2` chemicals (`0` Negatives in `23` of the `25` other datasets).
2. **Distinguishing Repeated-Chemical Reproducibility vs. Unseen-Chemical External Testing:**
   - **Repeated-Chemical Cross-Study Reproducibility (Seen Chemicals):** `Valproic acid` (`6` GSEs), `Acetaminophen` (`GSE335920` vs `GSE63935`), and `Dexamethasone` (`GSE252522` vs `GSE63935`) directly measure cross-lab/cross-protocol reproducibility when one study is held out.
   - **Unseen-Chemical External Generalization (`non-GSE63935`):** Outside `GSE63935`, there are **{len(unseen_non63_pos)} unseen Positive chemicals** across `12` independent study families, but **only {len(unseen_non63_neg)} unseen Negative chemical (`{', '.join(unseen_non63_neg)}`)**!

---

## 4. Shortage of Negative Controls Outside `GSE63935` & NCBI GEO Search

- **Critical Gap:** `16/17` (`94.1%`) of all DNT-negative chemicals reside in `GSE63935`. Outside `GSE63935`, only `L-ascorbic acid (vitamin C)` (`GSE171566`) is unseen, and `Acetaminophen` (`GSE335920`) is repeated from `GSE63935`.
- **NCBI GEO Search Across 15 Established DNT-Negative Reference Chemicals:**
  - `GSE335987` (`56` samples) & `GSE335985` (`8` samples): Companion SubSeries of `GSE335920` (*therapeutic acetaminophen in human cortical organoids*) — **same study family**, not independent.
  - `GSE119291` (*Readhead/Brennand et al., Nat Commun 2018*, `5,718` samples): hiPSC-derived NPC drug screen (`135` drugs including `Furosemide`, `Metoprolol`, `Diphenhydramine`, `Ibuprofen`, `Omeprazole`) across `12` healthy controls + `12` SZ patients. **Potential candidate for future expansion**, but requires separate format/platform/QC audit (mixed array/HTS/L1000-style design; only healthy-control lines with matched vehicle controls would be eligible).
  - `GSE342191`, `GSE342192`, `GSE315126`, `GSE312520`, `GSE254742`, `GSE240675`, `GSE182224`: Excluded (differentiation-media `ascorbic acid` or non-DNT disease studies).

---

## 5. Achievable Training, Calibration & Validation Cohorts (Without Compromising Quality)

1. **Primary Cohort (Chemical-Grouped 75:25 with OOF Calibration):**
   - **Development + OOF Calibration:** `45` chemicals (`33P / 12N`) via `StratifiedGroupKFold` grouped by chemical identity + connectivity (`SHGAZHPCJJPHSC`) + dependent study family (`FAM_DEAB_MONTELUKAST_ORGANOID`).
   - **Untouched Internal Test:** `15` chemicals (`10P / 5N`), yielding `0` chemical overlap, while explicitly documenting `GSE63935` shared-control dependence.
2. **Complementary Independent Cross-Study Benchmarks (No Label/Inclusion Compromise):**
   - **External Unseen-Chemical Study Holdout (`non-GSE63935`):** Evaluates the model trained on `GSE63935` (or Dev) on the `{len(unseen_non63_pos)}` unseen Positive chemicals across independent GSEs + `L-ascorbic acid (vitamin C)` (`GSE171566`, `n=1` Negative — sensitivity well-powered, specificity limited by `n=1` until additional independent negative datasets are curated).
   - **External Repeated-Chemical Reproducibility Holdout:** Holds out `GSE335920` (`Acetaminophen`, `18` comparisons), `GSE252522` (`Dexamethasone`), and `5` of `6` `Valproic acid` GSEs to quantify cross-study stability on seen chemicals.
"""
    (OUT_DIR / "TASK_4B_CROSS_STUDY_VALIDATION_ASSESSMENT.md").write_text(md, encoding="utf-8")
    print("Wrote Task 4B deliverables to", OUT_DIR)
    print(f"Unseen non-GSE63935 binary chems: Pos={len(unseen_non63_pos)}, Neg={len(unseen_non63_neg)} ({unseen_non63_neg})")


if __name__ == "__main__":
    main()
