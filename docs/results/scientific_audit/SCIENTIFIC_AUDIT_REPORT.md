# Targeted Scientific Audit & Metadata Repair Report — All 26 Processed Datasets

- **Branch:** `integration/consolidated-pipeline`
- **Scope:** Read-only scientific audit + non-destructive versioned Stage 7B/8A metadata repair (`outputs/repaired_v2/`) for all **26 processed datasets** and **271 treatment–control comparisons** (`Pilot` + `Waves 1–14`), independent of ongoing `GSE210682` Colab FASTQ processing.

## Executive Summary & Final Qualified Counts

| Metric | Count |
|:---|---:|
| **Total Audited Datasets** | **26** (`9` `PASS`, `17` `PASS_WITH_LIMITATIONS`, `0` `INSUFFICIENT_EVIDENCE`) |
| **Total Audited Comparisons** | **271** (`30` `PASS`, `241` `PASS_WITH_LIMITATIONS`, `0` `INSUFFICIENT_EVIDENCE`) |
| Comparisons with `de_genes_tested == 0` | **0** (all 271/271 reconciled to Stage 7B outputs) |
| Single-Chemical-Eligible Comparisons | **252** |
| Combination / Mixture Comparisons (excluded from single-chemical pooling) | **19** (`GSE324518` [1], `GSE234767` [2], `GSE171566` [16: 14 `MixN` + 2 `MixN + T3`]) |
| Low-Replication Comparisons (`n_treated <= 2` or `n_control <= 2`) | **188** (includes `GSE63935` [132 at **2 treated vs 4 control**], `GSE213302` [20 at 2v2], `GSE335920` [18 at 2v2], `GSE315127` [9 at 2v2], `GSE171566` [5 at 2v2], `GSE274212` [3 at 2v2], `GSE186814` [1 at 2v2]) |
| Versioned v2 Repaired Rows Verified Numerically Equivalent | **7,671,191** Stage 7B rows & **7,671,191** Stage 8A rows (`0` mismatches) |

## 1. Stage 7B & Stage 8A Metadata Repair (Versioned v2, Zero Reruns)
- **Root Cause Fixed in Code:**
  - [orchestrator.py](file:///C:/Projects/DNT-Organoid-AI/src/pipeline/orchestrator.py): Added `analysis_method="deseq2_wald"` and `test_statistic_type="wald"` to Stage 7B DESeq2 export (matching `limma_trend` / `moderated_t`), and built `contrast_metadata_map` from `sanitized_metadata` (`cell_type`, `donor_id`, `cell_line`, `organoid_type`) for Stage 8A.
  - [models.py](file:///C:/Projects/DNT-Organoid-AI/src/features/cross_study/models.py), [builder.py](file:///C:/Projects/DNT-Organoid-AI/src/features/cross_study/builder.py), [registry.py](file:///C:/Projects/DNT-Organoid-AI/src/features/cross_study/registry.py), [serialization.py](file:///C:/Projects/DNT-Organoid-AI/src/features/cross_study/serialization.py): Extended Stage 8A schema (`CANONICAL_LONG_COLUMNS`) with `exposure_duration_unit`, `cell_type`, `donor_id`, `cell_line`, `analysis_method`, and `test_statistic_type`.
- **Versioned Repaired Artifacts:** Generated `outputs/repaired_v2/<RUN_ID>/deseq2_results.v2.csv`, `condition_gene_response_registry.v2.csv`, and `numerical_equivalence_report.json` across all 26 runs via [repair_stage8a_stage7b_metadata_v2.py](file:///C:/Projects/DNT-Organoid-AI/scripts/production/repair_stage8a_stage7b_metadata_v2.py) without modifying original archived results.
- **Regression Tests:** Added [test_stage8a_metadata_preservation.py](file:///C:/Projects/DNT-Organoid-AI/tests/unit/test_stage8a_metadata_preservation.py) covering `RAW_COUNT`, `PROCESSED_EXPRESSION`, and `SINGLE_CELL_PSEUDOBULK` (`31 passed, 4 skipped` in `tests/features/cross_study/` + new unit test).

## 2. Specific Audit Investigations & Reconciliations
- **Zero `de_genes_tested` Investigation:** Resolved all 134 initially unmatched comparisons (`rel_` vs `contrast_` ID normalization, plus 5 single-cell pseudobulk IDs). **0/271** comparisons have zero tested genes.
- **`GSE63935` Replication Correction:** Verified from `data/metadata/GSE63935_canonical_metadata.json` (`272` samples, `132` relationships) that **all 132 comparisons are `2 treated vs 4 matched controls`** (not `2v2`).
- **`GSE129241` Empty GO BP (`0` rows vs `1,044` KEGG rows):** `deseq2_results.csv` contains `66,591` rows across 3 contrasts (`9,197` significant at `padj < 0.05`, `wald_statistic` range `[-59.194, +56.697]`). Thus GO BP emptiness is NOT caused by missing DE statistics; it occurred inside `clusterProfiler::gseGO(...)` caught by `tryCatch(..., error = function(e) NULL)` in [run_preranked_gsea.R](file:///C:/Projects/DNT-Organoid-AI/scripts/r/run_preranked_gsea.R#L195-L215), whereas `clusterProfiler::GSEA(..., TERM2GENE=kegg_rds)` succeeded (`1,044` rows).
- **`GSE213302` Stage 8C GSEA Timeout:** `execution.log` confirms `19/20` contrasts completed (`93,351 GO BP`, `6,593 KEGG` pathways), while `1/20` (`bhtquinol_100nm_8d`) timed out after `7200s` (Stage 7B DESeq2 and Stage 8A completed for all 20 contrasts).
- **Fractional-Count Provenance & Sensitivity Assessment:**
  - `GSE166297` (`94.1%` non-integer; `904/20,562` cells `>=10` with `>1%` rounding delta), `GSE171566` (`78.1%` non-integer; `972/16,154` `>1%`), `GSE324518` (`80.9%` non-integer; `3,288/9,970` `>1%`), `GSE335920` (`7.8%` non-integer; `30/20,508` `>1%`).
  - `GSE222509` (`GSE222509_RAW.tar` Salmon `quant.sf` has `EffectiveLength`, `TPM`, `NumReads`): summed `NumReads` and rounded without `tximport` offset. **Sensitivity analysis is recommended** for `GSE222509` (`DESeqDataSetFromTximport`) and `GSE324518` (`limma-voom` on unrounded expected counts) rather than assuming effective-length bias is negligible.

## 3. Dataset-Level Summary Table

| Dataset | Run ID | Input Format | Method | v21 / Proc Contrasts | Low-Rep | Combo/Mix | Status |
|:---|:---|:---|:---|---:|---:|---:|:---|
| **GSE232218** | `RUN_20261129_182654_GSE232218_3bf07923` | `rsem_expected_counts_author_integer` | `deseq2_wald` | 3 / 3 | 0 | 0 | `PASS_WITH_LIMITATIONS` |
| **GSE166297** | `RUN_20261130_003542_GSE166297_dc34efac` | `fractional_counts_rounded` | `deseq2_wald` | 10 / 10 | 0 | 0 | `PASS_WITH_LIMITATIONS` |
| **GSE335920** | `RUN_20261130_073716_GSE335920_21ee6bf8` | `fractional_counts_rounded` | `deseq2_wald` | 18 / 18 | 18 | 0 | `PASS_WITH_LIMITATIONS` |
| **GSE274212** | `RUN_20261130_175615_GSE274212_a7c7914e` | `integer_raw_counts` | `deseq2_wald` | 4 / 3 | 3 | 0 | `PASS_WITH_LIMITATIONS` |
| **GSE262517** | `RUN_20261130_180441_GSE262517_9c7bc017` | `integer_raw_counts` | `deseq2_wald` | 2 / 2 | 0 | 0 | `PASS` |
| **GSE157676** | `RUN_20261130_200449_GSE157676_1fedf333` | `integer_raw_counts` | `deseq2_wald` | 1 / 1 | 0 | 0 | `PASS` |
| **GSE232669** | `RUN_20261201_163906_GSE232669_d99c3eae` | `integer_raw_counts` | `deseq2_wald` | 2 / 2 | 0 | 0 | `PASS` |
| **GSE324518** | `RUN_20261201_165827_GSE324518_5f08fb57` | `fractional_counts_rounded` | `deseq2_wald` | 3 / 3 | 0 | 1 | `PASS_WITH_LIMITATIONS` |
| **GSE315127** | `RUN_20261201_171200_GSE315127_d926c7cd` | `integer_raw_counts` | `deseq2_wald` | 9 / 9 | 9 | 0 | `PASS_WITH_LIMITATIONS` |
| **GSE234766** | `RUN_20261201_175845_GSE234766_bf7087a4` | `integer_raw_counts` | `deseq2_wald` | 2 / 2 | 0 | 0 | `PASS` |
| **GSE234767** | `RUN_20261201_180953_GSE234767_c7be6e34` | `integer_raw_counts` | `deseq2_wald` | 4 / 4 | 0 | 2 | `PASS_WITH_LIMITATIONS` |
| **GSE348515** | `RUN_20261201_183130_GSE348515_4fbbc616` | `integer_raw_counts` | `deseq2_wald` | 4 / 4 | 0 | 0 | `PASS` |
| **GSE275931** | `RUN_20261201_192039_GSE275931_49f470c7` | `integer_raw_counts` | `deseq2_wald` | 1 / 1 | 0 | 0 | `PASS` |
| **GSE304103** | `RUN_20261201_192631_GSE304103_f42cdbf0` | `integer_raw_counts` | `deseq2_wald` | 12 / 12 | 0 | 0 | `PASS` |
| **GSE171566** | `RUN_20261201_203912_GSE171566_de1bd9b3` | `rsem_fractional_counts_rounded` | `deseq2_wald` | 20 / 30 | 5 | 16 | `PASS_WITH_LIMITATIONS` |
| **GSE213302** | `RUN_20261201_233112_GSE213302_5abf5d17` | `rsem_expected_counts_author_integer` | `deseq2_wald` | 20 / 20 | 20 | 0 | `PASS_WITH_LIMITATIONS` |
| **GSE187006** | `RUN_20261202_194608_GSE187006_c8656104` | `processed_continuous_log2` | `limma_trend` | 2 / 2 | 0 | 0 | `PASS` |
| **GSE186814** | `RUN_20261202_195310_GSE186814_9af277e3` | `single_cell_pseudobulk_umi` | `deseq2_wald` | 1 / 1 | 1 | 0 | `PASS_WITH_LIMITATIONS` |
| **GSE286054** | `RUN_20261202_200500_GSE286054_c340049f` | `single_cell_pseudobulk_umi` | `deseq2_wald` | 1 / 1 | 0 | 0 | `PASS_WITH_LIMITATIONS` |
| **GSE316010** | `RUN_20261202_201508_GSE316010_7618951e` | `single_cell_pseudobulk_umi` | `deseq2_wald` | 1 / 1 | 0 | 0 | `PASS_WITH_LIMITATIONS` |
| **GSE252522** | `RUN_20261202_205117_GSE252522_62f3bd64` | `single_cell_pseudobulk_umi` | `deseq2_wald` | 6 / 2 | 0 | 0 | `PASS_WITH_LIMITATIONS` |
| **GSE241071** | `RUN_20261202_205454_GSE241071_3c9ce432` | `single_cell_pseudobulk_umi` | `deseq2_wald` | 2 / 2 | 0 | 0 | `PASS_WITH_LIMITATIONS` |
| **GSE222509** | `RUN_20261202_210500_GSE222509_ee5690c5` | `salmon_numreads_rounded` | `deseq2_wald` | 1 / 1 | 0 | 0 | `PASS_WITH_LIMITATIONS` |
| **GSE63935** | `RUN_20261202_213655_GSE63935_9e2bbdec` | `tpm_log2_continuous` | `limma_trend` | 140 / 132 | 132 | 0 | `PASS_WITH_LIMITATIONS` |
| **GSE294524** | `RUN_20261204_214522_GSE294524_0abf6924` | `excel_integer_raw_counts` | `deseq2_wald` | 2 / 2 | 0 | 0 | `PASS` |
| **GSE129241** | `RUN_20261204_214650_GSE129241_28d28990` | `fpkm_log2_continuous` | `limma_trend` | 3 / 3 | 0 | 0 | `PASS_WITH_LIMITATIONS` |

## 4. Independent Full-File Verification & 271-Comparison Design Fidelity Audit
- **Full-File Row-by-Row Verification (`repair_stage8a_stage7b_metadata_v2.py`):** Verified all **7,671,191** Stage 7B rows and **7,671,191** Stage 8A rows independently across all 26 runs with **0** row-count mismatches, **0** contrast/gene ID mismatches, **0** statistical value mismatches, and **0** unmatched `contrast_id`s.
- **Metadata Completeness & Conflict Audit:**
  - **0 conflicts** in `compound_name`, normalized `dose_value`, `dose_unit`, `developmental_stage`, or `exposure_duration`.
  - **45 formatting-only `dose_original` differences** (`GSE324518` [1], `GSE315127` [9], `GSE171566` [30], `GSE187006` [2], `GSE186814` [1], `GSE286054` [1], `GSE316010` [1], e.g. `100.0 nM` vs `0.1 uM`, `'0.04X'` vs `'0.04'`, `'1000.0 uM'` vs `'1000.0'`).
  - **Filled missing fields in `v2`:** `GSE63935` (`developmental_stage` [132], `model_type` [132]), `GSE129241` (`model_type` [3]), `GSE187006` (`model_type` [2]), plus `cell_line` / `donor_id` / `cell_type` via `cell_line_or_source_identifier`, `donor_identifier`, and `source_material_type` across `biological_sources`.
  - **Genuinely unavailable fields preserved as empty:** `exposure_duration` in `GSE63935` (132 contrasts) and `GSE129241` (3 contrasts).
- **271-Comparison DE Sample-Pairing Audit:** Cross-checked `treatment_gsm_ids` and `control_gsm_ids` in original `deseq2_results.csv` against `canonical_metadata.json` across all **271 contrasts** (`0` replicate/GSM count mismatches), confirming concentration, exposure duration, developmental age, and biological conditions were respected in the original DE and pathway calculations.
