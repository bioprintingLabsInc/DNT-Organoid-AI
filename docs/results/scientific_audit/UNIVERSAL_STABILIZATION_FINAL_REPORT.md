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
- **`DEF-07` (Stage 8C Error Propagation):** Separated `OK`, `EMPTY_NO_ENRICHMENT`, and `ERROR` across `run_preranked_gsea.R`, `r_bridge.py`, and `pipeline.py`. Reproducing `GSE129241` on the updated runner revealed the exact previously swallowed R error: `"GO Biological Process GSEA execution failed: missing value where TRUE/FALSE needed"`.
- **`DEF-08` (Fractional / Estimated Counts Without Rounding or TPM Conflation):** Updated `src/routing/detector.py`, `src/routing/router.py`, `src/qc/matrix.py`, `src/qc/validator.py`, `src/differential_expression/limma_voom_runner.py`, and `scripts/r/run_limma_voom.R` so unrounded fractional expected counts / `NumReads` route as `estimated_counts` -> `BULK_RAW_COUNT_PIPELINE` -> `limma::voom` (`limma_voom_tmm_v1`) rather than integer rounding or TPM conflation.
- **`DEF-09` (Bulk Per-Contrast Isolation):** `orchestrator.py` isolates blocked/under-replicated bulk contrasts instead of halting all contrasts when at least 1 contrast is eligible, and filters `deseq2_results.csv` to `ELIGIBLE` contrasts.
- **`DEF-10` (Stage 3 Schema Gate):** Removed the `not config.force_route` bypass on Stage 3 `MetadataValidator` failure (`orchestrator.py`).
- **`DEF-11` (Stage 5 FASTQ Approval Gate vs. Handoff):** Preserved the intentional `BLOCKED` gate when `enable_raw_read_execution=False` while chaining emitted `count_matrix` into Stages 6A–8D when `enable_raw_read_execution=True` succeeds.

---

## 2. Discrepancy Reconciliations

1. **`GSE335920` Statistical Design Discrepancy:** `outputs/runs/RUN_20261130_073716_GSE335920_21ee6bf8/run_manifest.json` recorded `parameters.design_formula = "~ batch + condition"` (the `AnalysisRunConfig` default passed at invocation under commit `1e72d19a154109536a9ad86b138c39d23c764f69`), which was copied into `dataset_level_audit.csv`. However, `canonical_metadata.json` lacked sample-level `batch` covariates (`unreported_batch_cannot_exclude_batch_effect`), so `DesignResolver` reconstructed `~ condition` (`DESeq2(~ condition)`) at runtime, as recorded in `historical_271_design_verification.csv`.
2. **`271` vs. `272` Comparison Discrepancy:** `271` is the exact count of processed comparisons across all 26 historical datasets (`sum(processed_contrasts) = 271`, `comparison_level_audit.csv = 271`, `historical_271_design_verification.csv = 271`). `272` is the **sample count** of `GSE63935` (`272` GEO samples), not comparison count (`v21_manifest_contrasts` summed to `274` due to `GSE63935` 140 vs 132, `GSE274212` 4 vs 3, `GSE252522` 6 vs 2, `GSE171566` 20 vs 30).
3. **`DEF-05` Source-Code Reference Discrepancy:** On `391630c`, `cr.normalized_matrix` appeared at `src/pipeline/orchestrator.py:1299`; after extracting `_execute_stage8c_pathway` and `_execute_stage8d_evidence` above `run_governed_pipeline`, the Stage 8B block shifted to `src/pipeline/orchestrator.py:1816` (now fixed to `cr.diagnostic_normalized_matrix`).

---

## 3. Independent 26-Dataset Original-Source Audit & 5-Study (62-Comparison) Fractional Sensitivity Analysis

### Fractional-Count Sensitivity (`limma::voom` on Unrounded Original Counts vs. Historical `DESeq2` on Rounded Counts)
Original quantification verification confirmed `GSE166297`, `GSE335920`, `GSE324518` (`read_count_*`), and `GSE171566` are RSEM fractional expected counts, and `GSE222509` (`GSE222509_RAW.tar`) is Salmon v1.5.2 transcript `NumReads` summed without `tximport` `EffectiveLength` offset. Across all **62 comparisons**:

| Dataset | Contrasts | Mean Pearson `r(log2FC)` | Mean Spearman `rho(log2FC)` | Mean Pearson `r(stat)` | Mean FDR<0.05 Jaccard | Min Directional Concordance |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: |
| `GSE166297` | 10 | 0.9463 | 0.9792 | 0.9922 | 0.6870 | 1.0000 |
| `GSE335920` | 18 | 0.9608 | 0.9893 | 0.9803 | 0.4085 | 1.0000 |
| `GSE324518` | 3 | 0.9436 | 0.9747 | 0.9734 | 0.3345 | 1.0000 |
| `GSE171566` | 30 | 0.9319 | 0.9697 | 0.9209 | 0.3174 | 1.0000 |
| `GSE222509` | 1 | 0.9398 | 0.9385 | 0.9501 | 0.5555 | 1.0000 |

All 62 comparisons achieved **100% directional concordance (`1.0000`)** on shared significant DEGs (`r(log2FC) = 0.9319–0.9608`), supporting retention with `ACCEPT_WITH_LIMITATIONS` while routing future fractional counts through `limma_voom_tmm_v1`.

---

## 4. Final 271-Comparison Acceptance Register Summary

Full comparison-level register: `docs/results/scientific_audit/FINAL_271_COMPARISON_ACCEPTANCE_REGISTER.csv` (`271` rows):
- **`ACCEPT`:** `30` comparisons
- **`ACCEPT_WITH_LIMITATIONS`:** `218` comparisons (includes `GSE232218` `3` comparisons with Stage 8B network quarantined, `188` low-replication comparisons, `5` pseudobulk studies, and `62` fractional-count comparisons)
- **`EXCLUDE_FROM_SINGLE_CHEMICAL_POOLING`:** `19` comparisons (mixtures/combinations)
- **`CORRECTION_REQUIRED`:** `4` comparisons (`GSE213302 bhtquinol_100nm_8d` Stage 8C `7200s` timeout + `GSE129241` `3` contrasts with `gseGO` `"missing value where TRUE/FALSE needed"`)
