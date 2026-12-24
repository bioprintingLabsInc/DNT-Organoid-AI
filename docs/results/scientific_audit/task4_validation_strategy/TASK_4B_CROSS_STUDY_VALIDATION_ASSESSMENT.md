# Task 4B — Independent Cross-Study Validation & Negative-Control Assessment

**Status:** Pre-Stage 10 Scientific Feasibility Assessment (no signature discovery or model training initiated).

---

## 1. Dataset-by-Dataset Inventory (26 Datasets, 242 Comparisons, 112 Chemicals)

Full machine-readable table: `1_dataset_by_dataset_112_chemical_inventory.csv`.

| Dataset | Study Family | Comps | Unique Chems | Pos | Neg | Amb | Unl |
|---|---|---:|---:|---:|---:|---:|---:|
| GSE129241 | INDEP_GSE129241 | 3 | 1 | 1 | 0 | 0 | 0 |
| GSE157676 | INDEP_GSE157676 | 1 | 1 | 1 | 0 | 0 | 0 |
| GSE171566 | INDEP_GSE171566 | 14 | 3 | 1 | 1 | 0 | 1 |
| GSE186814 | INDEP_GSE186814 | 1 | 1 | 1 | 0 | 0 | 0 |
| GSE187006 | INDEP_GSE187006 | 2 | 1 | 1 | 0 | 0 | 0 |
| GSE210682 | INDEP_GSE210682 | 2 | 1 | 1 | 0 | 0 | 0 |
| GSE213302 | INDEP_GSE213302 | 20 | 20 | 2 | 0 | 8 | 10 |
| GSE222509 | INDEP_GSE222509 | 1 | 1 | 1 | 0 | 0 | 0 |
| GSE232218 | INDEP_GSE232218 | 3 | 2 | 1 | 0 | 0 | 1 |
| GSE232669 | FAM_DEAB_MONTELUKAST_ORGANOID (GSE232669 + GSE241071) | 2 | 2 | 1 | 0 | 1 | 0 |
| GSE234766 | FAM_DOPAMINE_CEREBRAL_DAY83 (GSE234766 + GSE234767) | 2 | 1 | 0 | 0 | 0 | 1 |
| GSE234767 | FAM_DOPAMINE_CEREBRAL_DAY83 (GSE234766 + GSE234767) | 2 | 2 | 1 | 0 | 0 | 1 |
| GSE241071 | FAM_DEAB_MONTELUKAST_ORGANOID (GSE232669 + GSE241071) | 2 | 2 | 1 | 0 | 1 | 0 |
| GSE252522 | INDEP_GSE252522 | 2 | 1 | 1 | 0 | 0 | 0 |
| GSE262517 | INDEP_GSE262517 | 2 | 1 | 1 | 0 | 0 | 0 |
| GSE274212 | INDEP_GSE274212 | 3 | 3 | 0 | 0 | 2 | 1 |
| GSE275931 | INDEP_GSE275931 | 1 | 1 | 0 | 0 | 1 | 0 |
| GSE286054 | INDEP_GSE286054 | 1 | 1 | 1 | 0 | 0 | 0 |
| GSE294524 | INDEP_GSE294524 | 2 | 1 | 0 | 0 | 1 | 0 |
| GSE304103 | INDEP_GSE304103 | 12 | 2 | 0 | 0 | 0 | 2 |
| GSE315127 | INDEP_GSE315127 | 9 | 3 | 1 | 0 | 0 | 2 |
| GSE316010 | INDEP_GSE316010 | 1 | 1 | 1 | 0 | 0 | 0 |
| GSE324518 | INDEP_GSE324518 | 2 | 2 | 0 | 0 | 0 | 2 |
| GSE335920 | INDEP_GSE335920 | 18 | 1 | 0 | 1 | 0 | 0 |
| GSE348515 | INDEP_GSE348515 | 4 | 1 | 1 | 0 | 0 | 0 |
| GSE63935 | INDEP_GSE63935 | 130 | 66 | 31 | 16 | 7 | 12 |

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
   - Holding out `GSE63935` as a LOSO test fold leaves **only `1` unseen Negative chemical (`L-ascorbic acid (vitamin C)` in `GSE171566`)** and `12` unseen Positive chemicals in the remaining `25` datasets — insufficient negatives to train or calibrate a binary classifier.
   - Conversely, holding out any single non-`GSE63935` dataset tests only `1`–`2` chemicals (`0` Negatives in `23` of the `25` other datasets).
2. **Distinguishing Repeated-Chemical Reproducibility vs. Unseen-Chemical External Testing:**
   - **Repeated-Chemical Cross-Study Reproducibility (Seen Chemicals):** `Valproic acid` (`6` GSEs), `Acetaminophen` (`GSE335920` vs `GSE63935`), and `Dexamethasone` (`GSE252522` vs `GSE63935`) directly measure cross-lab/cross-protocol reproducibility when one study is held out.
   - **Unseen-Chemical External Generalization (`non-GSE63935`):** Outside `GSE63935`, there are **12 unseen Positive chemicals** across `12` independent study families, but **only 1 unseen Negative chemical (`l-ascorbic acid (vitamin c)`)**!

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
   - **External Unseen-Chemical Study Holdout (`non-GSE63935`):** Evaluates the model trained on `GSE63935` (or Dev) on the `12` unseen Positive chemicals across independent GSEs + `L-ascorbic acid (vitamin C)` (`GSE171566`, `n=1` Negative — sensitivity well-powered, specificity limited by `n=1` until additional independent negative datasets are curated).
   - **External Repeated-Chemical Reproducibility Holdout:** Holds out `GSE335920` (`Acetaminophen`, `18` comparisons), `GSE252522` (`Dexamethasone`), and `5` of `6` `Valproic acid` GSEs to quantify cross-study stability on seen chemicals.
