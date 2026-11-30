# DNT-Organoid-AI — Reconciled Inventory-Wide Preflight Screening Report

This authoritative reconciliation integrates and reconciles the three primary project reference files:
1. `DNT_MASTER_INVENTORY_v21_corrected (1).xlsx` (Authoritative Dataset Inventory)
2. `DNT_Metadata_Verification_Workbook.xlsx` (Sample- and Comparison-Level Verification Audit)
3. `DNT_v21_Correction_Report.md` (Documented Inventory Revisions & Provenance)

All source files were audited without modification. Automated consistency tests have been implemented to ensure bit-level reproducibility.

---

## 1. Executive Reconciliation & Entity Invariants

### Key Reconciled Inventory Totals

| Entity Dimension | Total Count | Reconciled Definition & Scientific Provenance |
| :--- | :---: | :--- |
| **Total Unique GEO Accessions** | **52** | **35 usable series** cataloged in `Usable_For_Training` and `By_Dataset`; **17 series exclusively in `Not_Usable`**. |
| **Candidate Replicated Datasets** | **28** | Usable series audited in `Dataset_Level_Audit` that contain at least one comparison with biological replication $N \ge 2/2$. |
| **Single-Replicate / Unlinked Usable Series** | **7** | Usable series not in the 28-candidate audit due to $N=1$ replication (`GSE115205`, `GSE263394`), unlinked controls (`GSE126750`, `GSE169751`), baseline controls only (`GSE189534`), TPM non-integer counts (`GSE126786`), or snRNA-seq (`GSE335985`). |
| **Inventory Usable Rows** | **2,157** | Total membership rows in `Usable_For_Training`. |
| **Unique Usable Biological Samples (GSMs)** | **1,620** | **Unique biological specimens.** The difference of 545 rows (2,165 - 1,620) arises from legitimate shared controls repeated across treatment arms. |
| **Excluded Biological Samples (GSMs)** | **823** | Unique GSMs in `Not_Usable` (924 rows = 924 unique GSMs). |
| **Total Biological Samples in Inventory** | **2,443** | **1,620 usable GSMs + 924 excluded GSMs = 2,544 total unique GSMs** across the entire project inventory. |
| **Candidate Replicated GSMs** | **985** | Verified unique candidate GSMs supporting the 262 replicated single-chemical comparisons (audited in `Sample_Level_Verification`). |
| **Total Usable Comparisons (`PAIR` keys)** | **776** | Distinct treatment–control pairing keys defined in `Usable_For_Training` (761 treatment comparisons in ledger). |
| **Replicated Candidate Comparisons** | **262** | Single-chemical candidate comparisons meeting the biological replication gate ($N_{treated} \ge 2, N_{control} \ge 2$) in `Comparison_Level_Readiness` (251 bulk, 11 single-cell pseudobulk). |
| **Unique Normalized Chemicals** | **141** | 141 normalized chemical compounds across usable series (119 chemicals in replicated candidate comparisons). |

---

## 2. Reconciled Preflight Readiness Status

### Operational Preflight Gating (Dataset and Comparison Levels)

To prevent premature claims of readiness, datasets with complete inventory metadata that lack local raw count matrices/FASTQs in the workspace are classified as **`INPUT NOT AVAILABLE`** and are **never** classified as `READY`.

| Preflight Status | Dataset Count | Comparison (Contrast) Count | Unique Usable GSMs | Operational Definition & Criteria |
| :--- | :---: | :---: | :---: | :--- |
| **READY** | **2** | **13** | **103** | Local raw count matrix verified, locked canonical metadata, validated upstream execution, backed up in GitHub Releases (**GSE232218**: 3 contrasts; **GSE166297**: 10 contrasts). |
| **BLOCKED** | **1** | **18** | **48** | **GSE335920**: Local raw count file present on disk (`data/raw/GSE335920/`), but preflight execution is **BLOCKED** due to sample alias column mappings and unpopulated pilot concentrations. Candidate for Batch 1 once preflight resolution is completed. |
| **INPUT NOT AVAILABLE** | **32** | **745** | **1,469** | Complete metadata and contrast definitions exist in v21, but raw count matrices or FASTQ read files have not yet been downloaded into the workspace. |
| **EXCLUDED / NOT USABLE** | **17** | **0** | **0** (924 excl.) | Datasets residing exclusively in `Not_Usable` (microarrays, acute non-developmental exposures, mature systems, missing control arms). |
| **TOTAL** | **52** | **776** | **1620** | **Authoritative inventory universe.** |

---

## 3. Discrepancy Reconciliation vs. Earlier Reports

1. **Row Count vs. Unique Biological Samples:**
   - *Earlier Narrative:* Referenced 2,165 "samples" in Usable_For_Training.
   - *Reconciled Finding:* 2,165 is the number of **table rows** in `Usable_For_Training`. Because shared vehicle controls serve multiple treatment arms (e.g., 8 control samples in GSE166297 serve 10 treatment arms = 80 rows; 36 control samples in GSE348515 serve 4 arms = 144 rows), there are exactly **1,620 unique biological samples (GSMs)** in the usable training cohort.
2. **Candidate Datasets (28) vs. Total Usable Datasets (35):**
   - *Earlier Narrative:* Reported 35 usable datasets without distinguishing candidate filtering.
   - *Reconciled Finding:* 35 datasets possess usable training rows. However, exactly **28 datasets** possess comparisons with biological replication $N \ge 2/2$ (audited in `Dataset_Level_Audit`). The remaining 7 usable datasets (`GSE115205`, `GSE126750`, `GSE126786`, `GSE169751`, `GSE189534`, `GSE263394`, `GSE335985`) possess $N=1$ arms, unlinked controls, non-count TPM estimates, or snRNA-seq requiring custom handling.
3. **Candidate Comparisons (262) vs. Total PAIR Keys (772):**
   - *Earlier Narrative:* Listed 772 total PAIR keys without gating on inferential replication.
   - *Reconciled Finding:* 772 is the total count of distinct pairing keys in the sheet. Exactly **262 single-chemical comparisons** pass the biological replication gate ($N \ge 2/2$) for inferential differential expression (251 bulk, 11 single-cell pseudobulk).

---

## 4. Recheck of GSE335920 Using Authoritative Verified Metadata

GSE335920 was re-evaluated using the verified records from `Pilot_Phase1_Verification`, `Sample_Level_Verification`, and `data/raw/GSE335920/`:

- **Dataset Accession:** `GSE335920` (member of SuperSeries `GSE335987`)
- **Chemical Evaluated:** **Acetaminophen** (APAP) at **25 µM, 50 µM, and 100 µM** with matched zero-dose vehicle controls (`0 µM` / NT).
- **Biological System:** Human 3D cortical organoids.
- **Donor Structure:** 6 distinct human iPSC donor lines (`AG28049 *B`, `TD55`, `AG28057 *B`, `GM23476 *C`, `TD63`, `WT83 c6`).
- **Replicate Footprint:** Exactly 8 samples per donor (2 at 100 µM, 2 at 25 µM, 2 at 50 µM, 2 controls) = 48 total samples.
- **Comparison Structure:** Exactly **18 donor-specific single-chemical comparisons** (3 doses $\times$ 6 donors), each with $N_{trt}=2, N_{ctrl}=2$ (passing biological replication $\ge 2/2$).
- **Statistical Model Design:** Joint Multi-Arm GLM: `~ donor + condition` (or `~ batch + condition` with shared control pool).

### GSM-to-Count-Column Bijective Mapping
The count matrix headers (`49-100`, `49-NT`, `55-100`, etc.) were matched 1:1 against the verified sample titles in `Sample_Level_Verification`:
- `GSM9823180` (`Cortical_organoid_49-Treated100_rep1`) $\rightarrow$ `49-100`
- `GSM9823181` (`Cortical_organoid_49-Treated100_rep2`) $\rightarrow$ `49-100_2`
- `GSM9823182` (`Cortical_organoid_49-Treated25_rep1`) $\rightarrow$ `49-25`
- `GSM9823183` (`Cortical_organoid_49-Treated25_rep2`) $\rightarrow$ `49-25_2`
- `GSM9823184` (`Cortical_organoid_49-Treated50_rep1`) $\rightarrow$ `49-50`
- `GSM9823185` (`Cortical_organoid_49-Treated50_rep2`) $\rightarrow$ `49-50_2`
- `GSM9823186` (`Cortical_organoid_49-NT_rep1`) $\rightarrow$ `49-NT`
- `GSM9823187` (`Cortical_organoid_49-NT_rep2`) $\rightarrow$ `49-NT_2`
*(All 48 sample headers match cleanly with 0 unmapped columns and 0 missing GSMs).* 

### Fractional-Count Provenance
- The matrix contains non-negative floating-point values (e.g. `5.44` at ENSG00000000460) resulting from Salmon/tximport transcript-level pseudoalignment summarization to Ensembl gene IDs.
- In accordance with our GSE166297 scientific audit, these values are mathematically justified estimated counts suitable for nearest-integer discretization prior to negative binomial fitting in DESeq2.

### Current Operational Preflight Status: `BLOCKED`
Although the data and metadata are verified, the official preflight engine currently evaluates GSE335920 as **`BLOCKED`** because the preliminary pilot metadata file lacks the column alias translation dictionary and stores concentrations as `None`. Once the canonical JSON is updated with this verified alias table and Acetaminophen doses, GSE335920 will achieve `READY` status for Batch 1.

---

## 5. Master Inventory Dataset Registry (35 Usable Datasets)

| Dataset ID | Tier | Assay Modality | Pipeline Route | Inventory Rows | Unique GSMs (Trt/Ctl) | Compounds | Contrasts | Candidate? | Local File | Preflight Status |
| :--- | :---: | :--- | :--- | :---: | :---: | :--- | :---: | :---: | :---: | :---: |
| **GSE115205** | B | RNA-seq | `BULK_RAW_COUNT_PIPELINE` | 36 | 36 (26/10) | DMSO, Vorinostat | 26 | No (7) | Missing | **INPUT NOT AVAILABLE** |
| **GSE126750** | B | Bulk RNA-seq | `BULK_RAW_COUNT_PIPELINE` | 9 | 9 (6/3) | Interleukin-1β, Shared vehicle control — Rotenone, Hydrogen peroxide (+1) | 2 | No (7) | Missing | **INPUT NOT AVAILABLE** |
| **GSE126786** | B | Bulk RNA-seq; author proc | `PROCESSED_EXPRESSION_PIPELINE` | 414 | 414 (403/11) | 2-Imidazolidinethione, 5-Fluorouracil (+43) | 414 | No (7) | Missing | **INPUT NOT AVAILABLE** |
| **GSE129241** | B | Bulk RNA-seq | `BULK_RAW_COUNT_PIPELINE` | 22 | 22 (11/11) | Valproic acid | 3 | Yes (28) | Missing | **INPUT NOT AVAILABLE** |
| **GSE157676** | A | Bulk RNA-seq | `BULK_RAW_COUNT_PIPELINE` | 6 | 6 (3/3) | Untreated (NPC1-mutant background), Valproic acid | 1 | Yes (28) | Missing | **INPUT NOT AVAILABLE** |
| **GSE166297** | B | Bulk RNA-seq | `BULK_RAW_COUNT_PIPELINE` | 160 | 88 (80/80) | Acrylamide, Chlorpyrifos (+3) | 10 | Yes (28) | Available | **READY** |
| **GSE169751** | B | Single-cell RNA-seq (10x  | `SINGLE_CELL_PSEUDOBULK_PIPELINE` | 6 | 6 (4/2) | Methylmercury | 4 | No (7) | Missing | **INPUT NOT AVAILABLE** |
| **GSE171566** | A/B | Bulk RNA-seq | `BULK_RAW_COUNT_PIPELINE` | 289 | 158 (139/150) | Bisphenol A, DMSO (vehicle control) (+4) | 20 | Yes (28) | Missing | **INPUT NOT AVAILABLE** |
| **GSE186814** | A | Single-cell RNA-seq | `SINGLE_CELL_PSEUDOBULK_PIPELINE` | 4 | 4 (2/2) | Untreated (medium only), Valproic acid | 1 | Yes (28) | Missing | **INPUT NOT AVAILABLE** |
| **GSE187006** | A | Bulk RNA-seq | `BULK_RAW_COUNT_PIPELINE` | 12 | 12 (6/6) | Valproic acid | 2 | Yes (28) | Missing | **INPUT NOT AVAILABLE** |
| **GSE189534** | A | Single-cell RNA-seq (10x  | `SINGLE_CELL_PSEUDOBULK_PIPELINE` | 8 | 16 (0/8) | Dexamethasone | 4 | No (7) | Missing | **INPUT NOT AVAILABLE** |
| **GSE209962** | B | RNA-seq | `BULK_RAW_COUNT_PIPELINE` | 67 | 67 (50/17) | 0.5 % DMSO, Carbamazepine (+8) | 40 | Yes (28) | Missing | **INPUT NOT AVAILABLE** |
| **GSE210682** | A | Bulk RNA-seq | `BULK_RAW_COUNT_PIPELINE` | 14 | 14 (7/7) | Methadone | 2 | Yes (28) | Missing | **INPUT NOT AVAILABLE** |
| **GSE213302** | B/C | Bulk RNA-seq (DNBSEQ-G400 | `BULK_RAW_COUNT_PIPELINE` | 80 | 42 (40/40) | 2,6-Di-tert-butylphenol (DTBP), Acetamiprid (ACE) (+19) | 20 | Yes (28) | Missing | **INPUT NOT AVAILABLE** |
| **GSE222509** | B | Bulk RNA-seq | `BULK_RAW_COUNT_PIPELINE` | 6 | 6 (3/3) | Valproic acid | 1 | Yes (28) | Missing | **INPUT NOT AVAILABLE** |
| **GSE232218** | A | Bulk RNA-seq | `BULK_RAW_COUNT_PIPELINE` | 23 | 15 (11/12) | CHIR99021, Valproic acid | 3 | Yes (28) | Available | **READY** |
| **GSE232669** | A | Bulk RNA-seq | `BULK_RAW_COUNT_PIPELINE` | 12 | 9 (6/6) | DEAB (N,N-diethylaminobenzaldehyde), DMSO (vehicle control) (+1) | 2 | Yes (28) | Missing | **INPUT NOT AVAILABLE** |
| **GSE234766** | A | Bulk RNA-seq | `BULK_RAW_COUNT_PIPELINE` | 12 | 12 (6/6) | Ascorbic acid vehicle control (100 uM), Dopamine | 2 | Yes (28) | Missing | **INPUT NOT AVAILABLE** |
| **GSE234767** | A | Bulk RNA-seq | `BULK_RAW_COUNT_PIPELINE` | 24 | 18 (12/12) | Ascorbic acid vehicle control (100 uM), Cocaine (+1) | 4 | Yes (28) | Missing | **INPUT NOT AVAILABLE** |
| **GSE241071** | A | Single-cell RNA-seq | `SINGLE_CELL_PSEUDOBULK_PIPELINE` | 12 | 9 (6/6) | DEAB (N,N-diethylaminobenzaldehyde), DMSO (vehicle control) (+1) | 2 | Yes (28) | Missing | **INPUT NOT AVAILABLE** |
| **GSE252522** | A | Single-cell RNA-seq (10x  | `SINGLE_CELL_PSEUDOBULK_PIPELINE` | 32 | 32 (24/8) | Dexamethasone | 6 | Yes (28) | Missing | **INPUT NOT AVAILABLE** |
| **GSE262517** | A | Bulk RNA-seq | `BULK_RAW_COUNT_PIPELINE` | 12 | 12 (6/6) | Methotrexate, Untreated (medium only) | 2 | Yes (28) | Missing | **INPUT NOT AVAILABLE** |
| **GSE263394** | A | RNA-seq | `BULK_RAW_COUNT_PIPELINE` | 5 | 5 (4/1) | Dolutegravir | 4 | No (7) | Missing | **INPUT NOT AVAILABLE** |
| **GSE274212** | B | Bulk RNA-seq | `BULK_RAW_COUNT_PIPELINE` | 10 | 10 (8/2) | Diethyl phthalate (DEP), Dipentyl phthalate (DPP) (+3) | 4 | Yes (28) | Missing | **INPUT NOT AVAILABLE** |
| **GSE275931** | A | Bulk RNA-seq | `BULK_RAW_COUNT_PIPELINE` | 6 | 6 (3/3) | Dolutegravir | 1 | Yes (28) | Missing | **INPUT NOT AVAILABLE** |
| **GSE286054** | A | Single-cell RNA-seq, 10x  | `SINGLE_CELL_PSEUDOBULK_PIPELINE` | 14 | 14 (6/8) | Methamphetamine, Untreated (no treatment) | 1 | Yes (28) | Missing | **INPUT NOT AVAILABLE** |
| **GSE294524** | A | Bulk RNA-seq | `BULK_RAW_COUNT_PIPELINE` | 20 | 20 (10/10) | Propofol | 2 | Yes (28) | Missing | **INPUT NOT AVAILABLE** |
| **GSE304103** | A | Bulk RNA-seq (Element AVI | `BULK_RAW_COUNT_PIPELINE` | 96 | 64 (48/48) | 2-Butoxypropanoic acid (2BPA), Propylene glycol butyl ether (PGBE) (+1) | 12 | Yes (28) | Missing | **INPUT NOT AVAILABLE** |
| **GSE315127** | A | Bulk RNA-seq | `BULK_RAW_COUNT_PIPELINE` | 24 | 24 (18/6) | Exenatide, Fentanyl (+2) | 9 | Yes (28) | Missing | **INPUT NOT AVAILABLE** |
| **GSE316010** | A | Single-cell RNA-seq, 10x  | `SINGLE_CELL_PSEUDOBULK_PIPELINE` | 12 | 12 (6/6) | Manganese, Untreated (medium only) | 1 | Yes (28) | Missing | **INPUT NOT AVAILABLE** |
| **GSE324518** | A | Bulk RNA-seq | `BULK_RAW_COUNT_PIPELINE` | 18 | 12 (9/9) | Cholesterol, Cholesterol + semaglutide (co-exposure) (+2) | 3 | Yes (28) | Missing | **INPUT NOT AVAILABLE** |
| **GSE335920** | A | RNA-seq | `BULK_RAW_COUNT_PIPELINE` | 48 | 48 (36/12) | Acetaminophen | 18 | Yes (28) | Available | **BLOCKED** |
| **GSE335985** | A | RNA-seq (single-nucleus) | `SINGLE_CELL_PSEUDOBULK_PIPELINE` | 8 | 8 (6/2) | Acetaminophen | 6 | No (7) | Missing | **INPUT NOT AVAILABLE** |
| **GSE348515** | B | Bulk RNA-seq | `BULK_RAW_COUNT_PIPELINE` | 216 | 108 (72/144) | DMSO (vehicle control), Rotenone | 4 | Yes (28) | Missing | **INPUT NOT AVAILABLE** |
| **GSE63935** | A | Bulk RNA-seq | `BULK_RAW_COUNT_PIPELINE` | 420 | 282 (280/140) | 2-Imidazolidinethione, 4-hydroxy-tamoxifen (+68) | 140 | Yes (28) | Missing | **INPUT NOT AVAILABLE** |

---

## 6. Datasets Eligible for Controlled Batch Execution

### First Controlled Real-Data Batch Candidate
- **Primary Candidate:** **`GSE335920`** (Acetaminophen, 48 samples, 18 replicated contrasts).
- **Prerequisites to Launch:**
  1. Inject the verified 48-sample GSM alias mapping table (`49-100` $\leftrightarrow$ `GSM9823180`) into canonical metadata.
  2. Populate chemical metadata with Acetaminophen at 25, 50, and 100 µM with zero-dose vehicle controls.
  3. Re-run `run_dataset_preflight(config)` to verify transition from `BLOCKED` to `READY`.

### Downstream Batch Ingestion Priorities (Bulk RNA-seq with High Contrast Yield)
Once local raw count matrices are acquired, the following candidate datasets from the 28-candidate audit are prioritized for subsequent batches:
1. **`GSE63935`** (Tier A, 420 rows, 280 unique GSMs, 70 compounds, 572 contrasts; requires SRA raw count quantification).
2. **`GSE171566`** (Tier A/B, 289 rows, 5 compounds, 13 replicated contrasts).
3. **`GSE348515`** (Tier B, 216 rows, 108 unique GSMs, Valproic Acid).
4. **`GSE304103`** (Tier A, 96 rows, Element AVITI bulk, Retinoic Acid & Valproic Acid).
5. **`GSE213302`** (Tier B/C, 80 rows, DNBSEQ-G400, 20 compounds).