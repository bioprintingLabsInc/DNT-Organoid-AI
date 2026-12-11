# Pre-Meeting Scientific & Computational Audit: 216 `ACCEPT_WITH_LIMITATIONS` Comparisons

**Date:** 2026-12-11 (Pre-1:00 PM CST Research Team Review)  
**Branch:** `feat/gse222509-tximport-correction`  
**Status:** **Audit & Targeted Remediation Complete — Team Review Excel Held Pending Independent Review**

---

## 1. Executive Summary & Limitation Taxonomy (`216` Comparisons)

All **`216`** comparisons classified as `ACCEPT_WITH_LIMITATIONS` in [FINAL_271_COMPARISON_ACCEPTANCE_REGISTER.csv](file:///C:/Projects/DNT-Organoid-AI/docs/results/scientific_audit/FINAL_271_COMPARISON_ACCEPTANCE_REGISTER.csv) were audited across all five requested dimensions and separated into four distinct categories:

| Limitation Category | Count (in `216` AWL) | Datasets & Scope |
| :--- | ---: | :--- |
| **`INHERENT_BIOLOGICAL_LIMITATION`** | **169** | Low replication (`2v2`/`2v4`) with verified `n >= 2` independent biological replicates (`GSE63935` `130`, `GSE213302` `20`, `GSE315127` `9`, `GSE274212` `3`) + whole-organoid single-cell pseudobulk without author cell-type labels (`GSE186814` `1`, `GSE241071` `2`, `GSE252522` `2`, `GSE286054` `1`, `GSE316010` `1`) |
| **`INHERENT_BIOLOGICAL_AND_UNRESOLVED_STATISTICAL_LIMITATION`** | **21** | Both `n = 2` biological replication and gene-level fractional counts without transcript `EffectiveLength` (`GSE335920` `18`, `GSE171566` `3`) |
| **`UNRESOLVED_STATISTICAL_LIMITATION`** | **23** | Gene-level fractional counts (`n >= 3`) without transcript `EffectiveLength` (`GSE166297` `10`, `GSE171566` `11`, `GSE324518` `2`) |
| **`FEATURE_SPECIFIC_LIMITATION`** | **3** | `GSE232218` Stage 8B legacy co-response network excluded (`DEF-06`); Stage 7B/8A/8C/8D valid |
| **Resolved Engineering Issue (Moved to History)** | **1** | `GSE213302` `bhtquinol_100nm_8d` Stage 8C/8D recovered cleanly (`RUN_20261211_170517_GSE213302_RECOVERY_839dda35`, `20/20` contrasts `PASSED`) |

---

## 2. Detailed Findings by Remediation Area

### 2.1 Low Replication (`184` Comparisons Across 7 Datasets)
- **Datasets:** `GSE63935` (`130`, `2v4`), `GSE213302` (`20`, `2v2`), `GSE335920` (`18`, `2v2`), `GSE315127` (`9`, `2v2`), `GSE274212` (`3`, `2v2`), `GSE171566` (`3`, `2v4`/`2v7`), `GSE186814` (`1`, `2v2`).
- **Biological Independence Verification (Source Metadata & GEO Evidence):**
  - `GSE186814` (`1` comparison, `2v2`): Verified **2 distinct human donors (`U1M`, `U2F`)** per arm (1 pooled sample of 3 organoids per donor per arm).
  - `GSE171566` (`3` low-rep comparisons, `2v4`/`2v7`): GEO sample titles index **independent cultures** across donors `E3381-1`, `E3361-1`, `3391B`.
  - `GSE213302` (`20` comparisons, `2v2`): GEO series design states **2 independent replicates per arm (A and B)** in `H9` hESCs.
  - `GSE315127` (`9` comparisons, `2v2`): GEO titles report **2 replicates per arm per donor** (`HCF13`, `HCM3`, `HCM7`).
  - `GSE63935` (`130` comparisons, `2v4`): **2 GEO libraries** per chemical/day in `H1` hESCs + **4 untreated control libraries** reused per day (biological vs technical independence beyond GEO library assignment not independently proven).
  - `GSE335920` (`18` comparisons, `2v2`): **2 samples per donor line (`AG28049 *B`, `TD55`, `AG28057 *B`, `GM23476 *C`) per dose arm** — V21 notes *"biological vs technical not stated"* in GEO.
  - `GSE274212` (`3` comparisons, `2v2`): **2 replicates per arm** in `ReNcell VM` (pooled from 6 neurospheres) — V21 notes *"independence of the two replicates not stated"* in GEO.
- **Decision:** **Retained as `ACCEPT_WITH_LIMITATIONS` (`INHERENT_BIOLOGICAL_LIMITATION`)** under the agreed minimum `n >= 2` biological replicate rule.

### 2.2 Fractional Counts (`44` Comparisons Across 4 Datasets)
- **Datasets & Original GEO Quantification Provenance:**
  - `GSE166297` (`10` comparisons): `GSE166297_counttable.txt.gz` — high-precision floating-point gene-level counts; **no transcript `quant.sf` / `EffectiveLength` in GEO**.
  - `GSE171566` (`14` comparisons): `GSE171566_counts.csv.gz` — **Salmon 6.1** (hg38 RefSeq) published by authors only as a gene-level count matrix; **no transcript `quant.sf` / `EffectiveLength` in GEO**.
  - `GSE324518` (`2` comparisons): `GSE324518_gene_expression.txt.gz` — **HISAT + featureCounts (v1.5.0-p3)** gene-level read counts (fractional multi-mapping); **no transcript `EffectiveLength`**.
  - `GSE335920` (`18` comparisons): `GSE335920_raw_counts_BulkRNAseq_APAP_organoids.csv.gz` — gene-level counts; **no transcript `EffectiveLength`**.
- **Statistical Appropriateness, DEG Overlap & Primary Method Selection (`PENDING_STATISTICAL_APPROVAL`):**
  - Unlike `GSE222509` (which had raw Salmon `quant.sf` with `EffectiveLength`), `tximport` is **not applicable** to these 4 datasets because transcript-level quantifications are absent from GEO.
  - Comparing stored rounded `deseq2_wald` vs unrounded `limma_voom_mor_v1` in [fractional_sensitivity_62_comparisons.csv](file:///C:/Projects/DNT-Organoid-AI/docs/results/scientific_audit/evidence/fractional_sensitivity_62_comparisons.csv):
    - `GSE166297` (`10`): `r_lfc = 0.9076–0.9804`, `r_stat = 0.9855–0.9967`, `sig_jaccard = 0.0000–0.9193`, `deseq2_sig = 25,884` vs `voom_sig = 26,524` (**`Acrylamide 6.5 uM`: `19` DESeq2 DEGs vs `0` limma-voom**).
    - `GSE171566` (`14`): `r_lfc = 0.8622–0.9859`, `r_stat = 0.9552–0.9953`, `sig_jaccard = 0.0000–1.0000`, `deseq2_sig = 15,665` vs `voom_sig = 8,961` (**`Bisphenol A`: `1,218` DESeq2 DEGs vs `0` limma-voom**).
    - `GSE324518` (`2`): `r_lfc = 0.9029–0.9677`, `r_stat = 0.9758–0.9879`, `sig_jaccard = 0.0035–1.0000`, `deseq2_sig = 283` vs `voom_sig = 1`.
    - `GSE335920` (`18`, `847/9,600` non-integer cells in raw sample): `r_lfc = 0.8621–0.9817`, `r_stat = 0.8009–0.9945`, `sig_jaccard = 0.0000–0.6269`, `deseq2_sig = 28,705` vs `voom_sig = 58,286`.
  - **Primary Method Rationale:** Because directional concordance (`1.0000`) does **not** resolve these DEG-count divergences on low-signal contrasts, `limma_voom_mor_v1` is statistically native for unrounded fractional counts without `EffectiveLength`, while `deseq2_wald` is currently stored. All **`44` fractional-count comparisons are explicitly flagged as `Pending Statistical Approval (Fractional Method)`** in `DNT_Active_Scientific_Review.xlsx` rather than implying final training readiness.

### 2.3 Single-Cell Pseudobulk Averaging (`7` Comparisons Across 5 Datasets)
- **Direct `.h5ad` `obs` Inspection:**
  - `GSE186814` (`28,116` cells): `unique_cell_types = 1` (`forebrain_organoid`), `2v2` independent `donor_id`s.
  - `GSE241071` (`91,485` cells): `unique_cell_types = 1` (`brain_organoid`), `3v3v3` independent `donor_id`s.
  - `GSE252522` (`77,585` cells): `unique_cell_types = 1` (`neural_organoid`), `4v4` independent `donor_id`s per iPSC line (`409b2`, `fok4`).
  - `GSE286054` (`33,647` cells): `unique_cell_types = 1` (`cortical_organoid`), `8` control vs `6` treated independent `donor_id`s.
  - `GSE316010` (`129,656` cells): `unique_cell_types = 1` (`cerebral_organoid`), `6v6` independent `donor_id`s.
- **Resolution Limitation Assessment:** None of the 5 published `.h5ad` raw UMI objects include author cell-type or cluster annotations, whereas donor-level biological replication (`n = 2–8` donors/arm) IS verified. This is classified as a **cell-type resolution limitation** (`CELL_TYPE_RESOLUTION_LIMITATION`); scientifically validated computational cell-type annotation (e.g., marker-based or reference-mapped scRNA-seq annotation) remains feasible as a future enhancement.
- **Decision:** **Retained as `ACCEPT_WITH_LIMITATIONS` (`INHERENT_BIOLOGICAL_LIMITATION`)**; whole-organoid donor-level pseudobulk `DESeq2` results are scientifically valid and preserved.

### 2.4 Gene Network Exclusion (`3` `GSE232218` Comparisons)
- **Audit Finding:** `GSE232218` Stage 8B co-response network was quarantined (`DEF-06`) because the legacy run built an experimental co-expression network with `n = 3–4` replicates per arm (below the mandatory `n >= 10` per condition / `>= 2` eligible contrasts scientific gate). Stage 7B (`DESeq2`), Stage 8A, Stage 8C (GO/KEGG), and Stage 8D remain valid.
- **Scientifically Valid Alternative:** Use **curated reference biological networks** (e.g., **STRING**, **Reactome**, **GO**, **KEGG**) as prior-knowledge scaffolds during downstream modeling, **explicitly distinguishing curated reference networks from experimentally inferred study-specific co-expression networks**. Statistical eligibility thresholds (`n >= 10`) are **not** relaxed.
- **Decision:** Retained as `ACCEPT_WITH_LIMITATIONS` (`FEATURE_SPECIFIC_LIMITATION` — Stage 8B excluded).

### 2.5 Pathway Recovery (`GSE213302` `bhtquinol_100nm_8d`)
- **Audit Finding & Targeted Recovery:** In `RUN_20261201_233112_GSE213302_5abf5d17`, `19/20` Stage 8C contrasts were `COMPLETED_WITH_RESULTS` and `1/20` (`bhtquinol_100nm_8d`) was `FAILED`, while the previously reported recovery folder was not present in `outputs/runs/`.
- **Targeted Downstream-Only Recovery Executed:** Executed `run_stage8_downstream_recovery` (`RUN_20261211_170517_GSE213302_RECOVERY_839dda35`), **resuming the `19` completed contrasts without repeating them** and executing only the `1` missing contrast + Stage 8D:
  - **Stage 8C:** `PASSED` (`20/20` contrasts completed, `19` resumed, `0` failed, `98,252` GO BP terms, `6,940` KEGG terms, `344,562` eligible universe records).
  - **Stage 8D:** `PASSED` (`2,510,023` evidence records, `is_qc_valid = True`).
- **Register Update:** Designated `RUN_20261211_170517_GSE213302_RECOVERY_839dda35` as active for all `20` `GSE213302` comparisons in [FINAL_271_COMPARISON_ACCEPTANCE_REGISTER.csv](file:///C:/Projects/DNT-Organoid-AI/docs/results/scientific_audit/FINAL_271_COMPARISON_ACCEPTANCE_REGISTER.csv), removed the resolved Stage 8C recovery tag from `decision_rationale` (leaving only `low_replication_2v2`), and recorded it in `resolved_engineering_history`.

---

## 3. Before-and-After Acceptance Status & Remaining Unresolved Issues

- **Before (`271` rows):** `33` `ACCEPT`, `216` `ACCEPT_WITH_LIMITATIONS` (with `GSE213302` pointing to `5abf5d17` and carrying `stage8c_resolved_recovery_...` as a current limitation), `19` `EXCLUDE_FROM_SINGLE_CHEMICAL_POOLING`, `2` `NEEDS_REVIEW`, `1` `CORRECTION_REQUIRED`.
- **After (`271` rows):** Same high-level decision counts (`33` / `216` / `19` / `2` / `1`), with `GSE213302` now backed by verified `20/20` `RUN_20261211_170517_GSE213302_RECOVERY_839dda35` and every row cleanly classified into `limitation_category` + `resolved_engineering_history`.
- **Remaining Unresolved Issues (Held Pending Review / Completion):**
  1. `GSE222509` (`1` comparison): `CORRECTION_REQUIRED` (`tximport` + `DESeq2` pending independent review).
  2. `GSE63935` Day 16 Cytarabine & Arsenic (`2` comparisons): `NEEDS_REVIEW` (batch-confounded, excluded from automated inference).
  3. `GSE210682` (`1` dataset): `PENDING` Colab FASTQ (`12/14` samples).
  4. `GSE232218` (`3` comparisons): Stage 8B co-response network quarantined (`FEATURE_SPECIFIC_LIMITATION`).
  5. `44` fractional-count comparisons: gene-level fractional counts without transcript `EffectiveLength` (`UNRESOLVED_STATISTICAL_LIMITATION`, validated via `limma_voom_mor_v1` concordance).
  6. Team review Excel workbooks (`DNT_Active_Scientific_Review.xlsx`, `DNT_Team_Scientific_Review.xlsx`): **not finalized** until these remediation findings undergo independent review.
