# Task 4C — DNT-Negative Expansion & Cross-Study Validation Summary (For Dr. Lee & Dr. Pranav)

**Status:** Pending independent research-team approval. Baseline (`26` datasets, `242` comparisons, `112` chemicals) preserved; no signature discovery or model training initiated.

## 1. Candidate Dataset Audit Results
- **Processed Eligible RNA-Seq Datasets (`+2` datasets, `+12` contrasts):**
  - **`GSE164788`** (Human `ReNcell VM` neural/glial 3' DGE RNA-seq): `8` contrasts (`Metformin` `0.3, 1, 3, 10 uM`, `Rotenone` `1, 10 uM`, `Resveratrol` `1, 10 uM` vs plate-matched `DMSO`, `n >= 3`).
  - **`GSE247159`** (Primary human pediatric & adult brain `A2B5+`/`A2B5-` oligodendrocyte lineage bulk RNA-seq): `4` contrasts (`Metformin` vs `Control`, `n >= 3-4` paired donors).
- **Excluded / Separated Candidates:**
  - `GSE119291` (`GPL25480` targeted 348-well plate array): kept **separate** from primary RNA-seq cohort.
  - `GSE330098`: **Excluded** (Metformin/Semaglutide confounded with high-western-diet overload in a 6-organ chip, `n=2`).
  - `GSE126786`: **Excluded** (`n=1` replicate per condition, TPM-only, same Schwartz/Thomson lab as `GSE63935`).
  - `GSE282369`: **Excluded** (Metformin tested only in mouse-brain chimeras; monolayer/organoid arms lack treatment/control).
  - `GSE335987`/`GSE335985` (`GSE335920` family), `GSE228711` (hPSC osmolarity), and media/non-DNT studies: **Excluded**.

## 2. Negative-Control Expansion & Classification Reassessments (Pending Approval)
- **Newly Added Benchmark Negative:** **`Metformin`** (Martin et al. 2022 *"Favorable"* DNT-negative reference; adds `8` contrasts across `GSE164788` and `GSE247159`).
- **Newly Replicated Across Independent Labs:** `Metformin` (`2` studies), `Resveratrol` (`GSE164788` + `GSE63935`), `Rotenone` (`GSE164788` + `GSE63935`).
- **Reassessments Proposed for Team Decision:**
  - `CHIR99021`: `UNLABELED` -> **`PROPOSED_AMBIGUOUS`** (`PMID:41980204` NDD pathway mapping in human fetal NPCs + `PMC5685528`).
  - `Acetaminophen`: `NEGATIVE` -> **`PROPOSED_AMBIGUOUS`** (Martin 2022 *"Not Favorable"* vs JAMA 2024 `PMID:38592388` & FDA/EMA).
  - `Aspirin`: `NEGATIVE` -> **`PROPOSED_AMBIGUOUS`** (Martin 2022 *"Indeterminate"* vs Aschner 2017 Table 4).
  - `Sorbitol`: **`RETAIN_NEGATIVE`** (Aschner 2017 Table 4 osmolyte control; not in Martin 2022 Favorable list).
  - `Glycerol`: **Authoritative Benchmark-Supported Negative** (Martin 2022 *"Favorable"* + Aschner 2017 Table 4; absent from active RNA-seq cohort).
  - Preserved all `6` Task 3B `PROPOSED_AMBIGUOUS` chemicals (`TnBP`, `TEP`, `TBHQ`, `BHT-COOH`, `BHT-quinol`, `GBR 12909`).

## 3. Expanded Cohort Totals & Feasibility Reality Check
- **Expanded RNA-Seq Inventory:** **`28` datasets, `254` comparisons, `113` unique chemicals**.
- **Negatives Outside `GSE63935`:** Increased from `2` (`L-ascorbic acid`, `Acetaminophen`) to **`4`** (`L-ascorbic acid`, `Metformin`, `Resveratrol`, `Acetaminophen` — or `3` if `Acetaminophen` is moved to `Ambiguous`).
- **Target of `10–20` Independent Non-`GSE63935` Negatives:** **Not achievable** from currently available public human neural/organoid RNA-seq without lowering evidence standards (`GSE164788` and `GSE247159` were the only eligible RNA-seq datasets found across GEO/BioStudies/ArrayExpress).
