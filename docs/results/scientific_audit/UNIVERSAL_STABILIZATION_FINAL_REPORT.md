# Universal DNT Pipeline Stabilization & Scientific Revalidation Report

**Branch:** `feat/universal-stage8-storage-checkpoint-fixes`  
**Active Runs Preserved:** `GSE63935` (`task-12889` / `RUN_20261208_045655_GSE63935_53e3e750`), `GSE210682` Colab FASTQ processing, and all 26 historical run directories.  
**AI/ML Training Status:** Held pending independent review & production freeze approval.

---

## 1. Consolidated Universal Corrections Implemented (`DEF-01`–`DEF-11`)

- **`DEF-01` (Stage 8C Strict Status):** `_execute_stage8c_pathway` (`src/pipeline/orchestrator.py`) now requires `failed_count == 0` and `len(ckpt_state["contrasts"]) == len(contrast_results_list)` for `StageStatus.PASSED`; partial failures record `StageStatus.FAILED` while preserving completed contrast CSVs.
- **`DEF-02` & `DEF-03` (Legacy Stage 8C Migration, Full Checkpoint Compatibility & Downstream-Only Recovery):** Added `src/pipeline/stage8_recovery.py` (`migrate_legacy_stage8c_outputs`, `run_stage8_downstream_recovery`, `load_de_contrasts_from_csv`, `load_stage8a_registry_from_csv`) and full resume verification of `ranks_sha256` (`compute_ranked_genes_sha256`), `gene_reference_version`, `kegg_rds_sha256`, `software_versions`, and `gsea_parameters`.
- **`DEF-04` + Mandatory Storage Preflight:** Added `check_stage8d_storage_preflight` (`src/pipeline/stage8_recovery.py`), `retain_per_contrast_stage8d_csvs` (`src/pipeline/models.py`), `.tmp` atomic writes, row-count verification, and `stage8d_evidence_integrity.json` (`src/pipeline/orchestrator.py`).
- **`DEF-05` & `DEF-06` (Stage 8B Expression Integration, Partition Isolation & `GSE232218` Quarantine):** Wired `processed_dataset.matrix` and `cr.diagnostic_normalized_matrix` (`log2(x + 1)`), strengthened `src/features/coresponse/partitioning.py` and `orchestrator.py` for canonical IDs, mixture splitting, shared-control exclusion, and study-family grouping, and quarantined `GSE232218` (`LEGACY_QUARANTINED_CORESPONSE_STUDIES`) from predictive features.
- **`DEF-07` (Stage 8C Error Propagation & Zero-Weight Tie Guard):** Separated `OK`, `EMPTY_NO_ENRICHMENT`, and `ERROR` across `run_preranked_gsea.R`, `r_bridge.py`, and `pipeline.py`, and added infinitesimal deterministic zero-tie protection in `scripts/r/run_preranked_gsea.R` (`seq(eps_scale, -eps_scale, ...)` when exact `0.0` ties exist) to prevent `DOSE:::gseaScores` `0/0` `NaN` crashes (`"missing value where TRUE/FALSE needed"`).
- **`DEF-08` (Fractional / Estimated Counts Without Rounding or TPM Conflation):** Updated `src/routing/detector.py`, `src/routing/router.py`, `src/qc/matrix.py`, `src/qc/validator.py`, `src/differential_expression/limma_voom_runner.py`, `scripts/r/run_limma_voom.R`, and `src/pipeline/orchestrator.py` (`has_frac_counts` full-matrix scan and `limma_voom_median_of_ratios` / `moderated_t` provenance) so unrounded fractional counts route as `estimated_counts` -> `BULK_RAW_COUNT_PIPELINE` -> `limma::voom` (`limma_voom_mor_v1` using `DESeq2::estimateSizeFactorsForMatrix` median-of-ratios + `limma::voom(..., lib.size = eff_lib_size)`, since `edgeR` is not installed in host `R-4.4.3`).
- **`DEF-09` (Bulk Per-Contrast Isolation):** `orchestrator.py` isolates blocked/under-replicated bulk contrasts instead of halting all contrasts when at least 1 contrast is eligible, and filters `deseq2_results.csv` to `ELIGIBLE` contrasts.
- **`DEF-10` (Stage 3 Schema Gate):** Removed the `not config.force_route` bypass on Stage 3 `MetadataValidator` failure (`orchestrator.py`).
- **`DEF-11` (Stage 5 FASTQ Approval Gate vs. Handoff):** Preserved the intentional `BLOCKED` gate when `enable_raw_read_execution=False` while chaining emitted `count_matrix` into Stages 6A–8D when `enable_raw_read_execution=True` succeeds.

---

## 2. Discrepancy Reconciliations

1. **`GSE335920` Statistical Design Discrepancy:** `outputs/runs/RUN_20261130_073716_GSE335920_21ee6bf8/run_manifest.json` recorded `parameters.design_formula = "~ batch + condition"` (the `AnalysisRunConfig` default passed at invocation under commit `1e72d19a154109536a9ad86b138c39d23c764f69`), which was copied into `dataset_level_audit.csv`. However, `canonical_metadata.json` lacked sample-level `batch` covariates (`unreported_batch_cannot_exclude_batch_effect`), so `DesignResolver` reconstructed `~ condition` (`DESeq2(~ condition)`) at runtime, as recorded in `historical_271_design_verification.csv`.
2. **`271` vs. `272` Comparison Discrepancy:** `271` is the exact count of processed comparisons across all 26 historical datasets (`sum(processed_contrasts) = 271`, `comparison_level_audit.csv = 271`, `historical_271_design_verification.csv = 271`). `272` is the **sample count** of `GSE63935` (`272` GEO samples), not comparison count (`v21_manifest_contrasts` summed to `274` due to `GSE63935` 140 vs 132, `GSE274212` 4 vs 3, `GSE252522` 6 vs 2, `GSE171566` 20 vs 30).
3. **`DEF-05` Source-Code Reference Discrepancy:** On `391630c`, `cr.normalized_matrix` appeared at `src/pipeline/orchestrator.py:1299`; after extracting `_execute_stage8c_pathway` and `_execute_stage8d_evidence` above `run_governed_pipeline`, the Stage 8B block shifted to `src/pipeline/orchestrator.py:1816` (now fixed to `cr.diagnostic_normalized_matrix`).

---

## 3. Independent 26-Dataset Live NCBI GEO Audit & Finalized 5-Study (62-Comparison) Fractional Sensitivity (`limma_voom_mor_v1`)

Live NCBI GEO SOFT verification (`acc.cgi?acc=<GSE>&targ=self&form=text&view=quick`) against `data/raw/<GSE>/` confirmed `26/26` `all_pipeline_gsms_in_geo=True` and `26/26` `supp_match=True`.

### Fractional-Count Sensitivity (`limma_voom_mor_v1` on Unrounded Original Counts vs. Historical `DESeq2` on Rounded Counts)
Original quantification verification confirmed `GSE166297`, `GSE335920`, `GSE324518` (`read_count_*`), and `GSE171566` are RSEM fractional expected counts, and `GSE222509` (`GSE222509_RAW.tar`) is Salmon v1.5.2 transcript `NumReads` summed without `tximport` `EffectiveLength` offset. Across all **62 comparisons** using `DESeq2::estimateSizeFactorsForMatrix` + `limma::voom(..., lib.size = eff_lib_size)` (`limma_voom_mor_v1`):

| Dataset | Contrasts | Mean Pearson `r(log2FC)` | Mean Spearman `rho(log2FC)` | Mean Pearson `r(stat)` | Mean FDR<0.05 Jaccard | Min Directional Concordance |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: |
| `GSE166297` | 10 | 0.9464 | 0.9793 | 0.9931 | 0.7033 | 1.0000 |
| `GSE335920` | 18 | 0.9581 | 0.9884 | 0.9764 | 0.4188 | 1.0000 |
| `GSE324518` | 3 | 0.9432 | 0.9745 | 0.9844 | 0.3345 | 1.0000 |
| `GSE171566` | 30 | 0.9239 | 0.9643 | 0.9765 | 0.4056 | 1.0000 |
| `GSE222509` | 1 | 0.9395 | 0.9377 | 0.9633 | 0.5866 | 1.0000 |

All 62 comparisons achieved **100% directional concordance (`1.0000`)** on shared significant DEGs (`r(log2FC) = 0.9239–0.9581`), supporting retention with `ACCEPT_WITH_LIMITATIONS` while routing future fractional counts through `limma_voom_mor_v1` (`limma_voom_median_of_ratios`).

---

## 4. Stage 8C Recovery Resolution, `GSE63935` Checkpoint Verification & Full-Scale E2E Route Validation

- **`GSE129241` (`3` contrasts resolved):** `RUN_20261208_200557_GSE129241_RECOVERY_91d2105e` (`PASSED`), `3/3` contrasts completed (`15,324` GO BP, `1,044` KEGG terms, `437,388` Stage 8D evidence records).
- **`GSE213302` (`bhtquinol_100nm_8d` resolved):** `RUN_20261208_201417_GSE213302_RECOVERY_dd24e676` (`PASSED`), `20/20` contrasts completed (`19` resumed from migrated checkpoints, `1` executed with `timeout_seconds=3600`, `98,252` GO BP, `6,940` KEGG terms, `2,510,023` Stage 8D evidence records).
- **`GSE63935` Recovery Mechanism Verified:** `migrate_legacy_stage8c_outputs` on `RUN_20261208_045655_GSE63935_53e3e750` wrote `stage8c_checkpoints.json` with `43` `COMPLETED_WITH_RESULTS` and `87` `FAILED` (to resume) across `130` eligible contrasts (`2,446,340` Stage 8A records); Stage 8D storage preflight passed (`60.768 GB` free vs `12.373 GB` required with `retain_per_contrast_stage8d_csvs=False`).
- **Full-Scale Real-Data E2E Validation (All 6 Supported Routes):**
  1. Raw integer counts (`GSE275931`, `26,490` input genes -> `24,414` evaluated, `DESeq2`): `PASSED` (`130,186` Stage 8D records).
  2. Estimated fractional counts (`GSE222509` unrounded Salmon `NumReads`, `60,231` input genes -> `24,918` evaluated, `limma_voom_median_of_ratios`): `PASSED` (`131,539` Stage 8D records).
  3. Processed expression (`GSE187006`, `17,882` genes x `12` samples, `2` contrasts, `limma-trend`): `PASSED` (`232,776` Stage 8D records; Stage 8B cleanly blocked negative log-transformed values).
  4. Single-cell pseudobulk (`GSE186814_raw_umi.h5ad`, `36,601` genes -> `36,283` evaluated, `DESeq2`): `PASSED` (`153,105` Stage 8D records).
  5. FASTQ/SRA (`RAW_READ_PIPELINE`, `enable_raw_read_execution=False`): `BLOCKED` at Stage 6A (`RAW_READ_ALIGNMENT_HANDOFF_REQUIRED`).
  6. Published DEG (`DIFFERENTIAL_EXPRESSION_PIPELINE`, `GSE275931` `24,414`-gene table, after adding `adjusted_p_value` / `adjusted_p_value_bh` to `src/ingestion/deg_table_reader.py` `PADJ_ALIASES`): `PASSED` (`130,186` Stage 8D records).

---

## 5. Final 271-Comparison Acceptance Register Summary

Full comparison-level register: `docs/results/scientific_audit/FINAL_271_COMPARISON_ACCEPTANCE_REGISTER.csv` (`271` rows):
- **`ACCEPT`:** `33` comparisons
- **`ACCEPT_WITH_LIMITATIONS`:** `219` comparisons (includes `GSE232218` `3` comparisons with Stage 8B network quarantined, `188` low-replication comparisons, `5` pseudobulk studies, and `62` fractional-count comparisons)
- **`EXCLUDE_FROM_SINGLE_CHEMICAL_POOLING`:** `19` comparisons (mixtures/combinations)
- **`CORRECTION_REQUIRED`:** `0` comparisons
