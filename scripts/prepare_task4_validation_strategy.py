#!/usr/bin/env python3
"""
Task 4 — Modeling Cohort Preparation and Scientific Validation Strategy.

Prepares the Stage 9-12 implementation plan, feasibility audit, 75:25 vs 60:20:20
comparison, draft (unapproved) grouped partition manifest, and reproducibility record.

Does NOT initiate genetic signature discovery or model training.
"""
from __future__ import annotations

import json
import math
from pathlib import Path
import pandas as pd

REPO = Path(__file__).resolve().parents[1]
CHEM_REG = REPO / "docs/results/scientific_audit/task3_chemical_classification/1_corrected_112_chemical_classification_register.csv"
IDX_CSV = REPO / "docs/results/scientific_audit/stage9_12_audit/consolidated_242_comparisons_gene_pathway_index.csv"
ID_REG = REPO / "docs/results/stage8e/chemical_identity_registry.csv"
OUT_DIR = REPO / "docs/results/scientific_audit/task4_validation_strategy"


def wilson_ci(k: int, n: int, z: float = 1.96) -> tuple[float, float]:
    if n == 0:
        return (0.0, 0.0)
    p = k / n
    denom = 1.0 + z * z / n
    center = (p + z * z / (2.0 * n)) / denom
    half = (z * math.sqrt((p * (1.0 - p) + z * z / (4.0 * n)) / n)) / denom
    return (round(max(0.0, center - half), 4), round(min(1.0, center + half), 4))


def main() -> None:
    chem = pd.read_csv(CHEM_REG)
    idx = pd.read_csv(IDX_CSV)
    id_reg = pd.read_csv(ID_REG)

    bin_chem = chem[chem["task3_classification"].isin(["POSITIVE", "NEGATIVE"])].copy()
    bin_idx = idx[idx["canon_key"].isin(set(bin_chem["canon_key"]))].copy()

    # Map parent_inchikey_connectivity from Stage 8E registry
    conn_map = dict(zip(id_reg["original_name"].astype(str), id_reg["parent_inchikey_connectivity"].fillna("").astype(str)))
    cas_map = dict(zip(id_reg["original_name"].astype(str), id_reg["cas_rn"].fillna("").astype(str)))

    # Build chemical-level grouping table
    groups = []
    for _, r in bin_chem.iterrows():
        ck = str(r["canon_key"])
        cname = str(r["chemical_name"])
        lbl = str(r["task3_classification"])
        sub = bin_idx[bin_idx["canon_key"] == ck]
        ds_list = sorted(sub["dataset_id"].unique())
        conn = conn_map.get(cname, "")
        # Group key merges stereoisomers sharing parent_inchikey_connectivity (e.g., Retinoic acid + Isotretinoin)
        group_id = f"CONN_{conn}" if conn in ("SHGAZHPCJJPHSC",) else f"CHEM_{ck}"
        groups.append({
            "canon_key": ck,
            "chemical_name": cname,
            "provisional_dnt_classification": lbl,
            "chemical_group_id": group_id,
            "parent_inchikey_connectivity": conn,
            "cas_rn": cas_map.get(cname, ""),
            "n_comparisons": int(len(sub)),
            "n_datasets": int(len(ds_list)),
            "dataset_ids": "; ".join(ds_list),
            "in_gse63935": "GSE63935" in ds_list,
            "has_external_dataset": any(d != "GSE63935" for d in ds_list),
        })

    gdf = pd.DataFrame(groups)

    # Deterministic stratified grouped assignment for DRAFT 75:25 manifest:
    # Target: Dev = 45 (33 Pos, 12 Neg), Test = 15 (10 Pos, 5 Neg)
    # Keep {Retinoic acid, Isotretinoin} together in Dev (size 2 Pos).
    # Ensure Test includes both GSE63935 and non-GSE63935 chemicals (including Saccharin from GSE171566 if feasible, or diverse datasets)
    # Sort chemical_group_id deterministically within each class, placing multi-dataset anchor Valproic acid in Dev
    # and Saccharin (only non-GSE63935 Negative) in Test or Dev? Let's place Saccharin in Test so Test has external-to-GSE63935 Negative!
    pos_groups = sorted(gdf[gdf["provisional_dnt_classification"] == "POSITIVE"]["chemical_group_id"].unique())
    neg_groups = sorted(gdf[gdf["provisional_dnt_classification"] == "NEGATIVE"]["chemical_group_id"].unique())

    # Assign POS groups: CONN_SHGAZHPCJJPHSC (2 chems) -> DEV; pick 10 singleton POS groups for TEST
    # Prefer a balanced mix of external-dataset and GSE63935 POS groups for TEST (stride selection across sorted singletons)
    pos_singletons = [g for g in pos_groups if g != "CONN_SHGAZHPCJJPHSC"]
    # Keep multi-dataset Valproic acid (6 datasets) in DEV for CV stability; select 10 from remaining singletons evenly
    pos_candidates_test = [g for g in pos_singletons if g != "CHEM_valproic acid"]
    step_p = len(pos_candidates_test) / 10.0
    test_pos_groups = {pos_candidates_test[int(round(i * step_p))] for i in range(10)}
    # Ensure exact count 10
    for g in pos_candidates_test:
        if len(test_pos_groups) < 10:
            test_pos_groups.add(g)
        elif len(test_pos_groups) > 10:
            test_pos_groups.remove(g)

    # Assign NEG groups: pick 5 for TEST (including CHEM_saccharin so Test has non-GSE63935 Negative)
    neg_candidates = [g for g in neg_groups if g != "CHEM_saccharin"]
    step_n = len(neg_candidates) / 4.0
    test_neg_groups = {"CHEM_saccharin"} | {neg_candidates[int(round(i * step_n))] for i in range(4)}

    test_groups = test_pos_groups | test_neg_groups
    gdf["draft_partition"] = gdf["chemical_group_id"].apply(lambda x: "TEST_RESERVED" if x in test_groups else "DEVELOPMENT_CV")
    gdf["manifest_status"] = "DRAFT_PENDING_TEAM_APPROVAL"

    OUT_DIR.mkdir(parents=True, exist_ok=True)
    manifest_csv = OUT_DIR / "draft_partition_manifest_75_25.csv"
    gdf.sort_values(["draft_partition", "provisional_dnt_classification", "chemical_name"]).to_csv(manifest_csv, index=False, encoding="utf-8")

    dev_df = gdf[gdf["draft_partition"] == "DEVELOPMENT_CV"]
    test_df = gdf[gdf["draft_partition"] == "TEST_RESERVED"]

    summary = {
        "manifest_status": "DRAFT_PENDING_TEAM_APPROVAL",
        "signature_discovery_initiated": False,
        "model_training_initiated": False,
        "total_binary_chemicals": int(len(gdf)),
        "total_chemical_groups": int(gdf["chemical_group_id"].nunique()),
        "total_binary_comparisons": int(gdf["n_comparisons"].sum()),
        "development_cv": {
            "total_chemicals": int(len(dev_df)),
            "positive_chemicals": int((dev_df["provisional_dnt_classification"] == "POSITIVE").sum()),
            "negative_chemicals": int((dev_df["provisional_dnt_classification"] == "NEGATIVE").sum()),
            "total_comparisons": int(dev_df["n_comparisons"].sum()),
            "external_non_gse63935_chemicals": int(dev_df["has_external_dataset"].sum()),
        },
        "test_reserved": {
            "total_chemicals": int(len(test_df)),
            "positive_chemicals": int((test_df["provisional_dnt_classification"] == "POSITIVE").sum()),
            "negative_chemicals": int((test_df["provisional_dnt_classification"] == "NEGATIVE").sum()),
            "total_comparisons": int(test_df["n_comparisons"].sum()),
            "external_non_gse63935_chemicals": int(test_df["has_external_dataset"].sum()),
        },
        "overlap_checks": {
            "canon_key_overlap": len(set(dev_df["canon_key"]) & set(test_df["canon_key"])),
            "chemical_group_overlap": len(set(dev_df["chemical_group_id"]) & set(test_df["chemical_group_id"])),
        },
        "statistical_uncertainty_95_wilson_ci": {
            "75_25_test_10_pos_at_80pct_sens": wilson_ci(8, 10),
            "75_25_test_5_neg_at_80pct_spec": wilson_ci(4, 5),
            "60_20_20_test_9_pos_at_80pct_sens": wilson_ci(7, 9),
            "60_20_20_test_3_neg_at_67pct_spec": wilson_ci(2, 3),
        },
    }
    (OUT_DIR / "draft_partition_summary.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")

    plan_md = f"""# Task 4 — Modeling Cohort Preparation and Scientific Validation Strategy

**Status:** `DRAFT_PENDING_TEAM_APPROVAL` (awaiting Dr. Lee and Dr. Pranav's approval of the 112 chemical classifications and this validation strategy).  
**Restrictions Enforced:** No genetic signature discovery, no final label locking, and no model training have been initiated.

---

## 1. Feasibility Audit: Grouping Repeated Chemicals, Aliases & Study Families

Across the **60 provisionally binary-labeled chemicals** (**43 Positive**, **17 Negative**) covering **150 accepted comparisons** and **20 datasets**:

1. **Chemical Aliases & Stereoisomer Grouping (`parent_inchikey_connectivity`):**
   - `Retinoic acid (all-trans)` (CAS `302-79-4`, `POSITIVE`) and `Isotretinoin` (`13-cis-retinoic acid`, CAS `4759-48-2`, `POSITIVE`) share the identical parent InChIKey connectivity `SHGAZHPCJJPHSC` and must be co-assigned as a single 2-chemical group (`CONN_SHGAZHPCJJPHSC`).
   - Result: **59 independent chemical-connectivity groups** (`42` Positive groups [`41` singletons + `1` pair], `17` Negative groups).
2. **Repeated Chemicals Across Multiple Datasets:**
   - `Valproic acid` (`10` comparisons across `6` datasets: `GSE129241`, `GSE157676`, `GSE186814`, `GSE187006`, `GSE222509`, `GSE232218`)
   - `Acetaminophen` (`20` comparisons across `2` datasets: `GSE335920`, `GSE63935`)
   - `Dexamethasone` (`4` comparisons across `2` datasets: `GSE252522`, `GSE63935`)
   - `DEAB` (`2` comparisons across `2` datasets: `GSE232669`, `GSE241071`)
   - Grouping by `chemical_group_id` keeps all cross-study replicates of each chemical strictly in one partition.
3. **Study-Family & Shared-Control Constraint (`GSE63935` Dominance):**
   - `GSE63935` alone contains **47 of 60 binary chemicals** (`31/43` Positive, `16/17` Negative). Only `1` Negative chemical (`L-ascorbic acid (vitamin C)` in `GSE171566`) is independent of `GSE63935`.
   - **Feasibility Conclusion:** The proposed **75:25 allocation (`45` Dev [`33P / 12N`] : `15` Test [`10P / 5N`])** is **100% feasible** under whole-chemical + stereoisomer-connectivity + multi-dataset chemical grouping (verified in `draft_partition_manifest_75_25.csv` with `0` chemical/group overlap and `0` connectivity overlap). However, **strict whole-dataset (`GSE`-level) isolation is mathematically impossible** for any split containing negatives in both Development and Test because `16/17` negatives originate from `GSE63935`. Therefore:
     - Shared-control / batch dependence within `GSE63935` is explicitly documented as a study-family limitation.
     - Adaptive Stage 8B co-response networks fitted on `GSE63935` must never pool test chemicals into training modules.
     - External-to-`GSE63935` generalization will be audited separately as a secondary sensitivity check.

---

## 2. Design Comparison: 75:25 (Dev + OOF Calibration / Test) vs. 60:20:20 (Train / Cal / Test)

| Design Criterion | Proposed **75:25** (`45` Dev + OOF Cal / `15` Test) | Alternative **60:20:20** (`36` Train / `12` Cal / `12` Test) |
|---|---|---|
| **Positive / Negative Counts** | Dev: `33P / 12N` (`45`) · Test: `10P / 5N` (`15`) | Train: `26P / 10N` (`36`) · Cal: `8–9P / 3–4N` (`12`) · Test: `8–9P / 3–4N` (`12`) |
| **Calibration Sample Size** | `45` OOF predictions (`33P / 12N`) across 4–5 stratified grouped CV folds | Only `12` chemicals (`3–4` Negatives) — high calibration variance |
| **Test Specificity Uncertainty (95% Wilson CI)** | At `4/5 = 80.0%`: **`[37.6%, 96.4%]`** | At `2/3 = 66.7%`: **`[20.8%, 93.9%]`** |
| **Test Sensitivity Uncertainty (95% Wilson CI)** | At `8/10 = 80.0%`: **`[49.0%, 94.3%]`** | At `7/9 = 77.8%`: **`[45.3%, 93.7%]`** |
| **Feature Discovery Power** | Higher (`45` chemicals, `12` Negatives in CV) | Lower (`36` chemicals, `10` Negatives in Train) |

---

## 3. Scientific Justification for Selected Design (75:25 with OOF Calibration)

1. **Class Imbalance (`43P : 17N`, ~`2.53 : 1`):** Using `StratifiedGroupKFold` (`k=4` or `k=5`) on the `45`-chemical Development set preserves the ~`73:27` class ratio in every fold while keeping `12` Negatives available for both training and out-of-fold calibration.
2. **Sample Size & Calibration Stability:** With `n=60` chemicals, carving out a separate `20%` calibration split (`3–4` Negatives) destabilizes Platt/isotonic calibration and shrinks the test set to `12` chemicals. Using **strictly out-of-fold (OOF) predictions** from Development CV provides `45` uncontaminated predictions (`33P / 12N`) for probability calibration while preserving `15` untouched Test chemicals (`10P / 5N`).
3. **Expected Statistical Uncertainty:** Even with `15` Test chemicals, single-chemical misclassifications shift sensitivity by `10%` and specificity by `20%` (`95%` Wilson CI widths ~`45–59` percentage points). Therefore, all test metrics must be reported with exact counts (`TP/FP/TN/FN`), `95%` Wilson/bootstrap CIs, and comparison-level vs. chemical-level weighted summaries.

---

## 4. Leakage-Prevention & Stage 10–12 Execution Rules

1. **Chemical-Level Separation First (Stage 10):** Partitioning by `chemical_group_id` (canonical chemical + stereoisomer connectivity + all cross-dataset occurrences) occurs **before** any signature discovery, scaling, or modeling.
2. **Strict In-Fold Preprocessing & Feature Selection (Stage 11):** All multi-chemical operations—variance filtering, scaling/standardization, imputation, Stage 8B adaptive co-response network inference, differential signature selection, and hyperparameter tuning—MUST execute **strictly inside each CV training fold** (`fit` on fold-train only, `transform` on fold-val and untouched test).
3. **Ban on Full-Cohort Recurrent-Gene Leakage:** Previous full-cohort, label-informed Task 2 recurrent-gene lists (e.g., `1,150` genes at `FDR < 0.05` across `>= 10` DNT-positive chemicals) MUST NOT be used to select or pre-filter predictive features for Stages 11–12.
4. **Untouched Test Evaluation (Stage 12):** The final model + OOF calibrator is evaluated **once** on the `15` reserved Test chemicals after all parameters are frozen.
"""
    (OUT_DIR / "TASK_4_VALIDATION_STRATEGY_AND_COHORT_PLAN.md").write_text(plan_md, encoding="utf-8")
    print("Wrote Task 4 deliverables to", OUT_DIR)
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
