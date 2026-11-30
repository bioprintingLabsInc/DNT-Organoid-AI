# DNT-Organoid-AI — Inventory-Wide Preflight Screening Report

This report provides the authoritative, multi-tier preflight evaluation across all 52 dataset entries cataloged in `DNT_MASTER_INVENTORY_v21_corrected (1).xlsx`. The inventory workbook has been read and audited strictly without modification.

---

## 1. Executive Summary & Gating Metrics

### Dataset-Level and Comparison-Level Status Breakdown

| Preflight Status | Dataset Count | Comparison (Contrast) Count | Usable Samples | Operational Definition |
| :--- | :---: | :---: | :---: | :--- |
| **READY** | 2 | 13 | 183 | Complete local raw count files, locked canonical metadata, validated upstream results, backed up in GitHub Releases (GSE232218, GSE166297). |
| **BLOCKED** | 1 | 18 | 48 | Local count matrix available on disk (GSE335920), but preflight gate is BLOCKED due to sample alias mapping and unpopulated pilot concentrations. Candidate for Batch 1 once resolved. |
| **INPUT NOT AVAILABLE** | 32 | 745 | 1926 | Inventory metadata and contrast definitions verified in v21, but local raw count matrices/FASTQs are not yet downloaded into workspace. |
| **EXCLUDED / NOT USABLE** | 17 | 0 | 0 (823 excluded rows) | Datasets residing exclusively in `Not_Usable` sheet (microarrays, acute non-developmental exposures, mature systems, missing control arms). |
| **TOTAL** | **52** | **776** | **2157** | **Full inventory footprint.** |

---

## 2. Pipeline Modality and Route Compatibility

Across the 35 usable datasets (2,165 samples, 772 contrasts), the experimental modalities partition into the following execution routes:

| Pipeline Route | Datasets | Sample Count | Contrasts | Route Status & Action Required |
| :--- | :---: | :---: | :---: | :--- |
| **`BULK_RAW_COUNT_PIPELINE`** | 26 | 1647 | 337 | **Directly compatible with validated production pipeline.** Standard gene count matrices (Illumina, DNBSEQ-G400, Element AVITI). |
| **`SINGLE_CELL_PSEUDOBULK_PIPELINE`** | 8 | 96 | 25 | **Requires sample-level pseudobulking.** Sum UMIs per organoid/replicate before DESeq2 differential expression (10x Genomics scRNA-seq, snRNA-seq). |
| **`PROCESSED_EXPRESSION_PIPELINE`** | 1 | 414 | 414 | **Requantification or continuous modeling required.** GSE126786 author matrix contains non-integer TPMs; requires SRA raw count quantification or linear modeling. |
| **`QUANTSEQ_PIPELINE`** | 0 usable | 0 | 0 | Two QuantSeq datasets (GSE295444, GSE295447) are cataloged in `Not_Usable` due to disqualified control arms. |

---

## 3. Focused Evaluation of GSE335920 (Batch 1 Candidate)

- **Accession:** `GSE335920`
- **Biological System:** Human brain organoids (APAP neurodevelopmental exposure)
- **Assay:** Bulk RNA-seq (Illumina)
- **Local Raw File:** `data/raw/GSE335920/GSE335920_raw_counts_BulkRNAseq_APAP_organoids.csv.gz` (2,530,036 bytes, SHA-256: `e8d0aee3...`)
- **Sample Footprint:** 48 samples across 6 distinct donor lines (`AG28049 *B`, `TD55`, `AG28057 *B`, `GM23476 *C`, `TD63`, `WT83 c6`).
- **Evaluated Chemical:** **Acetaminophen** (APAP) at **25 µM, 50 µM, and 100 µM** with matched zero-dose vehicle controls (`0 µM`, NT / CTL).
- **Statistical Design:** `~ donor + condition` (paired donor blocks with 2 replicates per dose and 2 matched controls per donor line).

### Preflight Execution Findings on GSE335920
The automated preflight engine was executed on GSE335920. The evaluation returned **`BLOCKED`** with 7 invariant findings:
1. **`[ERROR] GSM_MAPPING - gsm_coverage`**: The 48 GSM identifiers in metadata (`GSM9823180`–`GSM9823227`) are missing from count matrix columns because the raw file headers use donor-dose aliases (e.g. `49-100`, `49-NT`, `55-100`) rather than GSM accessions.
2. **`[WARNING] GSM_MAPPING - matrix_extra_columns`**: The count matrix contains 48 column headers corresponding to donor aliases that require an explicit translation map to GSMs.
3. **`[ERROR] CHEMICAL_CONCENTRATION - dose_positive` & `dose_unit_present`**: In the preliminary pilot metadata file (`phase1_pilot_hierarchical_metadata.json`), exposure concentrations were unpopulated (`None`) with dose numbers stored as agent names (`'100'`, `'25'`, `'50'`), whereas the v21 inventory correctly specifies **Acetaminophen** at **25 µM, 50 µM, and 100 µM**.
4. **`[WARNING] FILE_FORMAT - count_fractional_estimates`**: Matrix values contain fractional count estimates requiring nearest-integer discretization justification.
5. **`[INFO] STAGE_ELIGIBILITY - stage_8b_heterogeneous_gating`**: Stage 8B within-study co-expression is appropriately gated as `BLOCKED` due to heterogeneous conditions, preventing Simpson's paradox.

> [!IMPORTANT]
> **Readiness Recommendation for GSE335920:**
> GSE335920 is scientifically suitable for Batch 1 execution via `BULK_RAW_COUNT_PIPELINE`, but must NOT be launched until: (a) a verified alias dictionary (`49-100` <-> `GSM9823180`) maps raw columns to canonical GSMs, and (b) chemical metadata is reconciled to Acetaminophen at 25, 50, 100 µM.

---

## 4. Master Inventory Dataset Registry (35 Usable Datasets)

| Dataset ID | Tier | Assay Modality | Pipeline Route | Samples (Trt / Ctl) | Compounds | Contrasts | Local File | Preflight Status | Action / Gating |
| :--- | :---: | :--- | :--- | :---: | :---: | :---: | :---: | :---: | :--- |
| **GSE115205** | B | RNA-seq | `BULK_RAW_COUNT_PIPELINE` | 36 (26/10) | DMSO, Vorinostat | 26 | Missing | **INPUT NOT AVAILABLE** | Complete inventory metadata available; local  |
| **GSE126750** | B | Bulk RNA-seq | `BULK_RAW_COUNT_PIPELINE` | 9 (6/3) | Interleukin-1β, Shared vehicle control — Rotenone, Hydrogen peroxide, TNFα + IL-1α | 2 | Missing | **INPUT NOT AVAILABLE** | Complete inventory metadata available; local  |
| **GSE126786** | B | Bulk RNA-seq; author process | `PROCESSED_EXPRESSION_PIPELINE` | 414 (403/11) | 2-Imidazolidinethione, 5-Fluorouracil, Acetaminophen (+42) | 414 | Missing | **INPUT NOT AVAILABLE** | Complete inventory metadata available; local  |
| **GSE129241** | B | Bulk RNA-seq | `BULK_RAW_COUNT_PIPELINE` | 22 (11/11) | Valproic acid | 3 | Missing | **INPUT NOT AVAILABLE** | Complete inventory metadata available; local  |
| **GSE157676** | A | Bulk RNA-seq | `BULK_RAW_COUNT_PIPELINE` | 6 (3/3) | Untreated (NPC1-mutant background), Valproic acid | 1 | Missing | **INPUT NOT AVAILABLE** | Complete inventory metadata available; local  |
| **GSE166297** | B | Bulk RNA-seq | `BULK_RAW_COUNT_PIPELINE` | 160 (80/80) | Acrylamide, Chlorpyrifos, Fluoxetine (+2) | 10 | Available | **READY** | Production run validated, completed, and back |
| **GSE169751** | B | Single-cell RNA-seq (10x Gen | `SINGLE_CELL_PSEUDOBULK_PIPELINE` | 6 (4/2) | Methylmercury | 4 | Missing | **INPUT NOT AVAILABLE** | Complete inventory metadata available; local  |
| **GSE171566** | A/B | Bulk RNA-seq | `BULK_RAW_COUNT_PIPELINE` | 289 (139/150) | Bisphenol A, DMSO (vehicle control), L-ascorbic acid (vitamin C) (+3) | 20 | Missing | **INPUT NOT AVAILABLE** | Complete inventory metadata available; local  |
| **GSE186814** | A | Single-cell RNA-seq | `SINGLE_CELL_PSEUDOBULK_PIPELINE` | 4 (2/2) | Untreated (medium only), Valproic acid | 1 | Missing | **INPUT NOT AVAILABLE** | Complete inventory metadata available; local  |
| **GSE187006** | A | Bulk RNA-seq | `BULK_RAW_COUNT_PIPELINE` | 12 (6/6) | Valproic acid | 2 | Missing | **INPUT NOT AVAILABLE** | Complete inventory metadata available; local  |
| **GSE189534** | A | Single-cell RNA-seq (10x Gen | `SINGLE_CELL_PSEUDOBULK_PIPELINE` | 8 (0/8) | Dexamethasone | 4 | Missing | **INPUT NOT AVAILABLE** | Complete inventory metadata available; local  |
| **GSE209962** | B | RNA-seq | `BULK_RAW_COUNT_PIPELINE` | 67 (50/17) | 0.5 % DMSO, Carbamazepine, Diphenhydramine (+7) | 40 | Missing | **INPUT NOT AVAILABLE** | Complete inventory metadata available; local  |
| **GSE210682** | A | Bulk RNA-seq | `BULK_RAW_COUNT_PIPELINE` | 14 (7/7) | Methadone | 2 | Missing | **INPUT NOT AVAILABLE** | Complete inventory metadata available; local  |
| **GSE213302** | B/C | Bulk RNA-seq (DNBSEQ-G400) | `BULK_RAW_COUNT_PIPELINE` | 80 (40/40) | 2,6-Di-tert-butylphenol (DTBP), Acetamiprid (ACE), Antioxidant 168 (AO168) (+18) | 20 | Missing | **INPUT NOT AVAILABLE** | Complete inventory metadata available; local  |
| **GSE222509** | B | Bulk RNA-seq | `BULK_RAW_COUNT_PIPELINE` | 6 (3/3) | Valproic acid | 1 | Missing | **INPUT NOT AVAILABLE** | Complete inventory metadata available; local  |
| **GSE232218** | A | Bulk RNA-seq | `BULK_RAW_COUNT_PIPELINE` | 23 (11/12) | CHIR99021, Valproic acid | 3 | Available | **READY** | Production run validated, completed, and back |
| **GSE232669** | A | Bulk RNA-seq | `BULK_RAW_COUNT_PIPELINE` | 12 (6/6) | DEAB (N,N-diethylaminobenzaldehyde), DMSO (vehicle control), Montelukast | 2 | Missing | **INPUT NOT AVAILABLE** | Complete inventory metadata available; local  |
| **GSE234766** | A | Bulk RNA-seq | `BULK_RAW_COUNT_PIPELINE` | 12 (6/6) | Ascorbic acid vehicle control (100 uM), Dopamine | 2 | Missing | **INPUT NOT AVAILABLE** | Complete inventory metadata available; local  |
| **GSE234767** | A | Bulk RNA-seq | `BULK_RAW_COUNT_PIPELINE` | 24 (12/12) | Ascorbic acid vehicle control (100 uM), Cocaine, Dopamine | 4 | Missing | **INPUT NOT AVAILABLE** | Complete inventory metadata available; local  |
| **GSE241071** | A | Single-cell RNA-seq | `SINGLE_CELL_PSEUDOBULK_PIPELINE` | 12 (6/6) | DEAB (N,N-diethylaminobenzaldehyde), DMSO (vehicle control), Montelukast | 2 | Missing | **INPUT NOT AVAILABLE** | Complete inventory metadata available; local  |
| **GSE252522** | A | Single-cell RNA-seq (10x Gen | `SINGLE_CELL_PSEUDOBULK_PIPELINE` | 32 (24/8) | Dexamethasone | 6 | Missing | **INPUT NOT AVAILABLE** | Complete inventory metadata available; local  |
| **GSE262517** | A | Bulk RNA-seq | `BULK_RAW_COUNT_PIPELINE` | 12 (6/6) | Methotrexate, Untreated (medium only) | 2 | Missing | **INPUT NOT AVAILABLE** | Complete inventory metadata available; local  |
| **GSE263394** | A | RNA-seq | `BULK_RAW_COUNT_PIPELINE` | 5 (4/1) | Dolutegravir | 4 | Missing | **INPUT NOT AVAILABLE** | Complete inventory metadata available; local  |
| **GSE274212** | B | Bulk RNA-seq | `BULK_RAW_COUNT_PIPELINE` | 10 (8/2) | Diethyl phthalate (DEP), Dipentyl phthalate (DPP), Dipropyl phthalate (DPrP) (+2) | 4 | Missing | **INPUT NOT AVAILABLE** | Complete inventory metadata available; local  |
| **GSE275931** | A | Bulk RNA-seq | `BULK_RAW_COUNT_PIPELINE` | 6 (3/3) | Dolutegravir | 1 | Missing | **INPUT NOT AVAILABLE** | Complete inventory metadata available; local  |
| **GSE286054** | A | Single-cell RNA-seq, 10x UMI | `SINGLE_CELL_PSEUDOBULK_PIPELINE` | 14 (6/8) | Methamphetamine, Untreated (no treatment) | 1 | Missing | **INPUT NOT AVAILABLE** | Complete inventory metadata available; local  |
| **GSE294524** | A | Bulk RNA-seq | `BULK_RAW_COUNT_PIPELINE` | 20 (10/10) | Propofol | 2 | Missing | **INPUT NOT AVAILABLE** | Complete inventory metadata available; local  |
| **GSE304103** | A | Bulk RNA-seq (Element AVITI) | `BULK_RAW_COUNT_PIPELINE` | 96 (48/48) | 2-Butoxypropanoic acid (2BPA), Propylene glycol butyl ether (PGBE), Untreated (0 mM, medium only) | 12 | Missing | **INPUT NOT AVAILABLE** | Complete inventory metadata available; local  |
| **GSE315127** | A | Bulk RNA-seq | `BULK_RAW_COUNT_PIPELINE` | 24 (18/6) | Exenatide, Fentanyl, Liraglutide (+1) | 9 | Missing | **INPUT NOT AVAILABLE** | Complete inventory metadata available; local  |
| **GSE316010** | A | Single-cell RNA-seq, 10x UMI | `SINGLE_CELL_PSEUDOBULK_PIPELINE` | 12 (6/6) | Manganese, Untreated (medium only) | 1 | Missing | **INPUT NOT AVAILABLE** | Complete inventory metadata available; local  |
| **GSE324518** | A | Bulk RNA-seq | `BULK_RAW_COUNT_PIPELINE` | 18 (9/9) | Cholesterol, Cholesterol + semaglutide (co-exposure), Semaglutide (+1) | 3 | Missing | **INPUT NOT AVAILABLE** | Complete inventory metadata available; local  |
| **GSE335920** | A | RNA-seq | `BULK_RAW_COUNT_PIPELINE` | 48 (36/12) | Acetaminophen | 18 | Available | **BLOCKED** | Candidate for Batch 1. Local count matrix ava |
| **GSE335985** | A | RNA-seq (single-nucleus) | `SINGLE_CELL_PSEUDOBULK_PIPELINE` | 8 (6/2) | Acetaminophen | 6 | Missing | **INPUT NOT AVAILABLE** | Complete inventory metadata available; local  |
| **GSE348515** | B | Bulk RNA-seq | `BULK_RAW_COUNT_PIPELINE` | 216 (72/144) | DMSO (vehicle control), Rotenone | 4 | Missing | **INPUT NOT AVAILABLE** | Complete inventory metadata available; local  |
| **GSE63935** | A | Bulk RNA-seq | `BULK_RAW_COUNT_PIPELINE` | 420 (280/140) | 2-Imidazolidinethione, 4-hydroxy-tamoxifen, 5-Fluorouracil (+67) | 140 | Missing | **INPUT NOT AVAILABLE** | Complete inventory metadata available; local  |

---

## 5. Excluded Inventory Datasets (17 Excluded-Only Datasets)

| Dataset ID | Assay | Samples | Reason for Exclusion / Non-Usability |
| :--- | :--- | :---: | :--- |
| **GSE140843** | Bulk RNA-seq | 11 | baseline / reference / excluded row: neither a treated nor a control arm |
| **GSE151239** | Microarray (not RNA-seq) | 7 | not count data (microarray): needs its own stratum |
| **GSE185644** | Bulk RNA-seq | 3 | its contrast did not qualify (no control arm, or the arm it serves was dropped); exposure UNKNOWN: not a developmental exposure |
| **GSE216991** | Bulk RNA-seq | 114 | mature (NT-type) test system, not a developing one; exposure N (acute): not a developmental exposure; mature (NT-type) test system, not a developing one |
| **GSE236956** | Bulk RNA-seq | 28 | its contrast did not qualify (no control arm, or the arm it serves was dropped) |
| **GSE250142** | Bulk RNA-seq | 8 | baseline / reference / excluded row: neither a treated nor a control arm |
| **GSE278489** | Bulk RNA-seq | 6 | not brain-scoped (tier C: peripheral or non-CNS); mature (NT-type) test system, not a developing one |
| **GSE281225** | Bulk RNA-seq | 45 | exposure N (acute): not a developmental exposure; mature (NT-type) test system, not a developing one; exposure BORDERLINE: not a developmental exposure; mature (NT-type) test system, not a developing one |
| **GSE285507** | Bulk RNA-seq | 12 | mature (NT-type) test system, not a developing one; exposure N (acute): not a developmental exposure; mature (NT-type) test system, not a developing one |
| **GSE295444** | Bulk 3' mRNA-seq (Lexogen QuantSeq) | 257 | its contrast did not qualify (no control arm, or the arm it serves was dropped); exposure N (acute): not a developmental exposure |
| **GSE295447** | Bulk 3' mRNA-seq (Lexogen QuantSeq) | 247 | its contrast did not qualify (no control arm, or the arm it serves was dropped); exposure N (acute): not a developmental exposure |
| **GSE305998** | Bulk RNA-seq | 22 | not brain-scoped (tier C: peripheral or non-CNS); not brain-scoped (tier C: peripheral or non-CNS); exposure BORDERLINE: not a developmental exposure |
| **GSE306251** | Bulk RNA-seq | 21 | mature (NT-type) test system, not a developing one; exposure UNKNOWN: not a developmental exposure; mature (NT-type) test system, not a developing one |
| **GSE333295** | Microarray (not RNA-seq) | 9 | not count data (microarray): needs its own stratum; mature (NT-type) test system, not a developing one; not count data (microarray): needs its own stratum; exposure N (acute): not a developmental exposure; mature (NT-type) test system, not a developing one |
| **GSE46798** | Microarray (not RNA-seq) | 12 | not count data (microarray): needs its own stratum |
| **GSE99140** | Microarray (not RNA-seq) | 9 | not brain-scoped (tier C: peripheral or non-CNS); not count data (microarray): needs its own stratum; mature (NT-type) test system, not a developing one; not brain-scoped (tier C: peripheral or non-CNS); not count data (microarray): needs its own stratum; exposure BORDERLINE: not a developmental exposure; mature (NT-type) test system, not a developing one |
| **PRJNA802072** | Bulk RNA-seq | 12 | its contrast did not qualify (no control arm, or the arm it serves was dropped); exposure UNKNOWN: not a developmental exposure |

---

## 6. Preflight Screening Conclusion & Recommended Next Steps

1. **Production Baseline Preserved:** Completed production runs `GSE232218` and `GSE166297` remain locked, untouched, and confirmed in GitHub Release `v2026.11-pilot-results`.
2. **Controlled Batch Preparation:** Before initiating GSE335920, the alias-to-GSM translation map and chemical concentrations must be authored into canonical metadata and validated by `preflight.py` to achieve `READY` status.
3. **Downstream Ingestion Roadmap:** For remaining bulk-count datasets (e.g. GSE63935, GSE171566, GSE348515), raw count tables should be acquired before scheduling execution.
4. **No Premature Execution:** No DESeq2, GSEA, or new production pipelines were initiated during this screening.