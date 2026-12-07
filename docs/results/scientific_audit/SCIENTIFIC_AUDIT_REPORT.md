# Targeted Scientific Audit — All 26 Processed Datasets

- **Branch:** `integration/consolidated-pipeline`
- **Scope:** Read-only scientific audit of all **26 processed datasets** and **271 treatment–control comparisons** (`Pilot` + `Waves 1–14`), independent of ongoing `GSE210682` Colab FASTQ processing.

## Executive Summary & Final Qualified Counts

| Metric | Count |
|:---|---:|
| **Total Audited Datasets** | **26** |
| Datasets `PASS` / `PASS_WITH_LIMITATIONS` | 1 / 25 (**26 qualified**) |
| Datasets `CORRECTION_REQUIRED` / `INSUFFICIENT_EVIDENCE` (DE engine) | 0 / 0 |
| **Total Audited Comparisons** | **271** |
| Comparisons `PASS` / `PASS_WITH_LIMITATIONS` | 2 / 269 (**271 qualified**) |
| Low-Replication Comparisons (`2 vs 2` biological replicates) | 188 |
| Combination / Mixture Comparisons (excluded from single-chemical pooling) | 19 |
| **Unique Chemical / Agent Strings (All)** | **120** |
| **Unique Single-Chemical Agents (Pre-DNT Label Qualification)** | **115** |

## 1. Fractional & Estimated Count Handling
- **Integer Raw Counts (`11` bulk datasets → `DESeq2`):** `GSE274212`, `GSE262517`, `GSE157676`, `GSE232669`, `GSE315127`, `GSE234766`, `GSE234767`, `GSE348515`, `GSE275931`, `GSE304103`, `GSE294524` (Excel-extracted). Verified non-negative integers; `DESeq2` is statistically exact.
- **Single-Cell Pseudobulk UMI Counts (`5` datasets → `DESeq2`):** `GSE186814`, `GSE286054`, `GSE316010`, `GSE252522`, `GSE241071`. Integer UMI sums aggregated per organoid/sample; `DESeq2` is appropriate for whole-organoid pseudobulk inference.
- **Fractional / Estimated Counts Rounded to Integer (`7` datasets → `DESeq2`):**
  - Author-supplied fractional matrices rounded to nearest integer (`src/qc/matrix.py:58` enforces `integer_like_counts_required`, `scripts/r/run_deseq2_contrast.R:85` casts `storage.mode(mat) <- 'integer'`): `GSE166297`, `GSE335920`, `GSE324518`, `GSE171566` (RSEM expected counts).
  - RSEM expected counts already author-rounded in GEO: `GSE232218`, `GSE213302`.
  - Salmon v1.5.2 `NumReads` summed to Ensembl 104 genes and rounded (`GSE222509`).
  - **Statistical Qualification:** Integer rounding of RSEM/Salmon expected counts without `tximport` `lengthScaledTPM`/effective-length offset is standardly acceptable for gene-level `DESeq2` when isoform switching is minor, but genes with strong differential transcript usage (DTU) may exhibit slight effective-length bias; flagged as `PASS_WITH_LIMITATIONS`.
- **Continuous Expression (`3` datasets → `limma-trend`):** `GSE187006` (processed log2), `GSE63935` (`log2(TPM+1)`), `GSE129241` (`log2(FPKM+1)`). None were forced through `DESeq2`; all 3 ran `scripts/r/run_limma_trend.R` with `moderated_t`.

## 2. Experimental Design, Replication & Confounders
- **Biological Replication:** All **271/271** comparisons have `n >= 2` independent biological replicates per arm (`0` pseudoreplicated `n=1` comparisons; `0` duplicate `biological_replicate_id`s within any contrast). **188 comparisons** have `n = 2 vs 2` (driven primarily by `GSE63935` [132], `GSE213302` [20], `GSE335920` [18], `GSE315127` [9], `GSE171566` [5], `GSE274212` [3], `GSE186814` [1]) and are retained with `PASS_WITH_LIMITATIONS`.
- **Donor / Cell Line / Batch Stratification:** Multi-donor and multi-stage studies (`GSE171566`, `GSE315127`, `GSE304103`, `GSE213302`, `GSE232218`, `GSE166297`) are stratified into donor- and stage-specific contrasts (`~ condition`), and `GSE335920` explicitly models `~ batch + condition`.
- **Combination & Mixture Treatments:** `GSE324518` (`Cholesterol + Semaglutide`), `GSE234767` (`Cocaine + ROS inhibitor`, `Dopamine + ROS inhibitor`), and `GSE171566` (`MixN`, `MixN + T3`) are explicitly preserved as combination/mixture labels in Stage 8D and are NOT misclassified as single-chemical exposures.

## 3. Cross-Study Integration (Stage 7B, 8A, 8C, 8D)
- **Stage 8D (`chemical_gene_pathway_evidence.csv`):** Preserves `compound_name`, `dose_value`, `dose_unit`, `exposure_duration`, `developmental_stage`, `model_type`, and `contrast_id` across all 26 datasets, keeping missing fields explicitly empty rather than fabricating values.
- **Pipeline-Level Finding in Stage 8A (`condition_gene_response_registry.csv`):** For all **23 `DESeq2` datasets**, `build_condition_gene_response_registry` (`src/pipeline/orchestrator.py:1048`) emits blank `''` for `compound_name`, `dose_value`, `dose_unit`, `developmental_stage`, `exposure_duration`, and `model_type` (populated only for the 3 `limma-trend` datasets), and Stage 7B `deseq2_results.csv` leaves `analysis_method` blank on the 23 `DESeq2` runs. Additionally, neither Stage 8A nor Stage 8D includes dedicated `cell_type` or `donor_id`/`cell_line` columns (those remain in `canonical_metadata.json`). **Recommended Corrective Action:** Enrich Stage 8A `condition_gene_response_registry.csv` from `canonical_metadata` (matching Stage 8D) and populate `analysis_method='deseq2_wald'` in Stage 7B without rerunning `DESeq2`.
- **Stage 8C (`GSE129241`):** `gsea_go_bp_results.csv` has `0` rows while `gsea_kegg_results.csv` has `1,044` rows (documented, dataset retained).

## 4. Dataset-Level Summary Table

| Dataset | Run ID | Input Format | Method | Contrasts | Low-Rep (`n=2`) | Combo/Mix | Status |
|:---|:---|:---|:---|---:|---:|---:|:---|
| **GSE232218** | `RUN_20261129_182654_GSE232218_3bf07923` | `rsem_expected_counts_author_integer` | `DESeq2` | 3 | 0 | 0 | `PASS_WITH_LIMITATIONS` |
| **GSE166297** | `RUN_20261130_003542_GSE166297_dc34efac` | `fractional_counts_rounded` | `DESeq2` | 10 | 0 | 0 | `PASS_WITH_LIMITATIONS` |
| **GSE335920** | `RUN_20261130_073716_GSE335920_21ee6bf8` | `fractional_counts_rounded` | `DESeq2` | 18 | 18 | 0 | `PASS_WITH_LIMITATIONS` |
| **GSE274212** | `RUN_20261130_175615_GSE274212_a7c7914e` | `integer_raw_counts` | `DESeq2` | 3 | 3 | 0 | `PASS_WITH_LIMITATIONS` |
| **GSE262517** | `RUN_20261130_180441_GSE262517_9c7bc017` | `integer_raw_counts` | `DESeq2` | 2 | 0 | 0 | `PASS_WITH_LIMITATIONS` |
| **GSE157676** | `RUN_20261130_200449_GSE157676_1fedf333` | `integer_raw_counts` | `DESeq2` | 1 | 0 | 0 | `PASS_WITH_LIMITATIONS` |
| **GSE232669** | `RUN_20261201_163906_GSE232669_d99c3eae` | `integer_raw_counts` | `DESeq2` | 2 | 0 | 0 | `PASS_WITH_LIMITATIONS` |
| **GSE324518** | `RUN_20261201_165827_GSE324518_5f08fb57` | `fractional_counts_rounded` | `DESeq2` | 3 | 0 | 1 | `PASS_WITH_LIMITATIONS` |
| **GSE315127** | `RUN_20261201_171200_GSE315127_d926c7cd` | `integer_raw_counts` | `DESeq2` | 9 | 9 | 0 | `PASS_WITH_LIMITATIONS` |
| **GSE234766** | `RUN_20261201_175845_GSE234766_bf7087a4` | `integer_raw_counts` | `DESeq2` | 2 | 0 | 0 | `PASS_WITH_LIMITATIONS` |
| **GSE234767** | `RUN_20261201_180953_GSE234767_c7be6e34` | `integer_raw_counts` | `DESeq2` | 4 | 0 | 2 | `PASS_WITH_LIMITATIONS` |
| **GSE348515** | `RUN_20261201_183130_GSE348515_4fbbc616` | `integer_raw_counts` | `DESeq2` | 4 | 0 | 0 | `PASS_WITH_LIMITATIONS` |
| **GSE275931** | `RUN_20261201_192039_GSE275931_49f470c7` | `integer_raw_counts` | `DESeq2` | 1 | 0 | 0 | `PASS_WITH_LIMITATIONS` |
| **GSE304103** | `RUN_20261201_192631_GSE304103_f42cdbf0` | `integer_raw_counts` | `DESeq2` | 12 | 0 | 0 | `PASS_WITH_LIMITATIONS` |
| **GSE171566** | `RUN_20261201_203912_GSE171566_de1bd9b3` | `rsem_fractional_counts_rounded` | `DESeq2` | 30 | 5 | 16 | `PASS_WITH_LIMITATIONS` |
| **GSE213302** | `RUN_20261201_233112_GSE213302_5abf5d17` | `rsem_expected_counts_author_integer` | `DESeq2` | 20 | 20 | 0 | `PASS_WITH_LIMITATIONS` |
| **GSE187006** | `RUN_20261202_194608_GSE187006_c8656104` | `processed_continuous_log2` | `limma_trend` | 2 | 0 | 0 | `PASS` |
| **GSE186814** | `RUN_20261202_195310_GSE186814_9af277e3` | `single_cell_pseudobulk_umi` | `DESeq2` | 1 | 1 | 0 | `PASS_WITH_LIMITATIONS` |
| **GSE286054** | `RUN_20261202_200500_GSE286054_c340049f` | `single_cell_pseudobulk_umi` | `DESeq2` | 1 | 0 | 0 | `PASS_WITH_LIMITATIONS` |
| **GSE316010** | `RUN_20261202_201508_GSE316010_7618951e` | `single_cell_pseudobulk_umi` | `DESeq2` | 1 | 0 | 0 | `PASS_WITH_LIMITATIONS` |
| **GSE252522** | `RUN_20261202_205117_GSE252522_62f3bd64` | `single_cell_pseudobulk_umi` | `DESeq2` | 2 | 0 | 0 | `PASS_WITH_LIMITATIONS` |
| **GSE241071** | `RUN_20261202_205454_GSE241071_3c9ce432` | `single_cell_pseudobulk_umi` | `DESeq2` | 2 | 0 | 0 | `PASS_WITH_LIMITATIONS` |
| **GSE222509** | `RUN_20261202_210500_GSE222509_ee5690c5` | `salmon_numreads_rounded` | `DESeq2` | 1 | 0 | 0 | `PASS_WITH_LIMITATIONS` |
| **GSE63935** | `RUN_20261202_213655_GSE63935_9e2bbdec` | `tpm_log2_continuous` | `limma_trend` | 132 | 132 | 0 | `PASS_WITH_LIMITATIONS` |
| **GSE294524** | `RUN_20261204_214522_GSE294524_0abf6924` | `excel_integer_raw_counts` | `DESeq2` | 2 | 0 | 0 | `PASS_WITH_LIMITATIONS` |
| **GSE129241** | `RUN_20261204_214650_GSE129241_28d28990` | `fpkm_log2_continuous` | `limma_trend` | 3 | 0 | 0 | `PASS_WITH_LIMITATIONS` |
