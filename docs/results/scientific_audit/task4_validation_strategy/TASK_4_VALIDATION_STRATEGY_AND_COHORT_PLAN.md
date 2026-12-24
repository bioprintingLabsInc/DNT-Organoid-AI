# Task 4 — Modeling Cohort Preparation and Scientific Validation Strategy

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
