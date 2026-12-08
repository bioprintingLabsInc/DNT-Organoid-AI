# Permanent Metadata Integrity & Historical Verification Acceptance Report

- **Branch:** `integration/consolidated-pipeline`
- **Baseline Commit:** `62a88c0` (also incorporating Colab recovery commit `49c0ea1` and `c195d69` without interrupting `GSE210682` Colab execution)
- **Scope:** Unified canonical contrast-metadata architecture, exact unique contrast matching, Stage 3B/8A/8D integrity gates (with failed Stage 8A QC blocking Stage 8D), independent 271-comparison historical design verification (including `run_manifest.json` / `execution.log` comparison and `pb_<GSM>_...` single-cell sample tracing), Stage 8C expected vs. completed reconciliation, non-destructive `v2` Stage 7B/8A/8D artifact repair, corrected `v2` artifact inventory, and all-route end-to-end + deliberate-failure regression testing.

---

## 1. Root-Cause Resolution & Source-Code Changes

1. **Unified Contrast Metadata Extraction ([builder.py](file:///C:/Projects/DNT-Organoid-AI/src/response_builder/builder.py)):**
   - Added `extract_canonical_contrast_context(metadata, contrast_id=None)` reusing `extract_metadata_value` and `resolve_developmental_age`.
   - Extracts `biological_source_ids`, `organoid_context_ids`, `treatment_exposures` (preserving multi-chemical mixtures), `concentration_or_dose` + canonical unit, `exposure_duration` + canonical unit, `exposure_start_time_or_stage`, `washout_or_recovery_duration`, and **separately** preserves `developmental_age_or_stage_at_exposure` vs. `treatment_collection_age_or_stage` / `control_collection_age_or_stage` without substituting one for the other.
   - Eliminated `contrast_id.endswith(rid)` fallback matching in `extract_canonical_contrast_context`; now matches only exact canonical/derived candidate IDs and raises `ValueError` if `> 1` relationship matches.
2. **Route Parity & Covariate Blocking ([limma_runner.py](file:///C:/Projects/DNT-Organoid-AI/src/differential_expression/limma_runner.py), [published_adapter.py](file:///C:/Projects/DNT-Organoid-AI/src/differential_expression/published_adapter.py), [router.py](file:///C:/Projects/DNT-Organoid-AI/src/routing/router.py), [pseudobulk.py](file:///C:/Projects/DNT-Organoid-AI/src/single_cell/pseudobulk.py)):**
   - Replaced duplicated metadata extractors in `limma_runner.py` and `published_adapter.py` with `extract_canonical_contrast_context`, populating `biological_source_ids`, `organoid_context_ids`, `exposure_start_time_or_stage`, `washout_or_recovery_duration`, and collection-age fields on `DifferentialExpressionContrastResult`.
   - Wired `DesignResolver.resolve(...)` into `limma_runner.py` and updated `execute_limma_trend_r` `coldata.tsv` generation so paired `biological_source` and `batch` blocking covariates and confounding blocks are enforced identically to DESeq2.
   - Preserved `published_analysis_method` and `published_test_statistic_type` in `published_adapter.py` and [orchestrator.py](file:///C:/Projects/DNT-Organoid-AI/src/pipeline/orchestrator.py#L716-L740) (never mislabeling published DEG results as `deseq2_wald`), and registered `published_*` keys in `_ROUTING_EXECUTION_KEYS`.
   - Preserved `studies[0].public_accessions` and fixed `exposure_id` provenance entity-reference precedence in `src/single_cell/pseudobulk.py`.
3. **`DesignResolver` Value-Record Hardening ([design.py](file:///C:/Projects/DNT-Organoid-AI/src/differential_expression/design.py)):**
   - Added `_clean_meta_str` using `extract_metadata_value` in `resolve_sample_biological_source`, `resolve_sample_batch`, and `DesignResolver.resolve` (`get_bio_rep`) so structured `value_record` dicts are unwrapped cleanly and `"unknown"`/`"missing_not_reported"`/`"not_applicable"` sentinels are ignored.
4. **Stage 8A Separate Ages & Integrity Gate Activation ([models.py](file:///C:/Projects/DNT-Organoid-AI/src/features/cross_study/models.py), [builder.py](file:///C:/Projects/DNT-Organoid-AI/src/features/cross_study/builder.py), [serialization.py](file:///C:/Projects/DNT-Organoid-AI/src/features/cross_study/serialization.py), [qc.py](file:///C:/Projects/DNT-Organoid-AI/src/features/cross_study/qc.py), [orchestrator.py](file:///C:/Projects/DNT-Organoid-AI/src/pipeline/orchestrator.py)):**
   - Added separate `exposure_age` and `collection_age` columns to `ConditionGeneResponseRecord` and `CANONICAL_LONG_COLUMNS` (no cross-substitution).
   - Wired `MetadataIntegrityChecker` as mandatory Stage `stage_3b_metadata_integrity` in `orchestrator.py`.
   - Extended `audit_registry_qc` to verify compound, dose/unit, duration/unit, `exposure_age`, `collection_age`, `model_type`, `cell_type`, `donor_id`, `cell_line`, `analysis_method`, and `test_statistic_type` against `contrasts` and `canonical_metadata`, failing `stage_8a_cross_study` when `not reg_qc.is_valid`.
   - When `not reg_qc.is_valid`, `orchestrator.py` clears `registry = None` so `stage_8d_evidence` is `SKIPPED` and cannot consume invalid Stage 8A registry records.
   - Updated `stage_8d_evidence` in `orchestrator.py` to set `StageStatus.FAILED` whenever `all_qc_valid` is `False`.

---

## 2. Independent Verification of 26 Datasets & 271 Historical Comparisons

Executed [verify_and_repair_all_stages_v2.py](file:///C:/Projects/DNT-Organoid-AI/scripts/production/verify_and_repair_all_stages_v2.py) across all **26** datasets and **271** comparisons ([historical_271_design_verification.json](file:///C:/Projects/DNT-Organoid-AI/docs/results/scientific_audit/historical_271_design_verification.json), [historical_271_design_verification.csv](file:///C:/Projects/DNT-Organoid-AI/docs/results/scientific_audit/historical_271_design_verification.csv)):
- **Stage 8C Contrast Reconciliation:** **271** expected contrasts across **26/26** datasets -> **269** completed in Stage 8C (`0` unmatched `contrast_id`s), with all exceptions explicitly reconciled:
  - `GSE213302`: `19/20` contrasts completed; `contrast_GSE213302_exp_GSE213302_01_cond_exp_GSE213302_01_gse213302_nsc_bhtquinol_100nm_8d_vs_cond_exp_GSE213302_01_control` timed out after `7200s`.
  - `GSE63935`: `131/132` contrasts completed; `rel_cond_exp_GSE63935_01_meropenem_5.0ug/mL_day_21_vs_cond_exp_GSE63935_01_control_untreated_day_21` has 0 Stage 8C rows.
  - `GSE129241`: `3/3` KEGG contrasts completed (`1,044` rows), `0/3` GO BP rows (`gseGO` returned 0 rows inside R `tryCatch`).
- **Historical Execution Evidence & Commit-Level Design Reconstruction:**
  - **Directly Verified Runtime Evidence (`271/271`):** `run_manifest.json` (`route_name`, `stage_7b_deseq2 == "PASSED"`), `execution.log` (Bioconductor DESeq2 / limma-trend runner invocation), `deseq2_results.csv` (`gsm_pairing_exact_match == True` across all 271 contrasts, including `7/7` single-cell pseudobulk `pb_<GSM>_...` pairings), and `run_manifest.json:git_commit_sha` (present for `25/26` runs / `139/271` comparisons).
  - **Historically Reconstructed Designs (`139/271` across `25/26` runs):** Reconstructed without re-running differential expression by loading `src/differential_expression/design.py`, `pipeline.py`, `limma_runner.py`, and `src/pipeline/orchestrator.py` directly from each run's recorded `git_commit_sha` against its original effective metadata (`outputs/runs/<RUN_ID>/canonical_metadata.json` for `23` runs / `134` comparisons; `data/metadata/<DS>_canonical_metadata.json` fallback for `GSE187006` [`2`] and `GSE129241` [`3`]):
    - `134` DESeq2 comparisons (`23` runs): historical `DesignResolver` at each run's `git_commit_sha` produces `DESeq2(~ condition)`, matching current `DesignResolver` (`formula_consistent_with_history == True`), and historical `orchestrator.py` passed `sanitized_metadata.get("samples", [])` to `run_differential_expression`.
    - `5` `limma-trend` comparisons with recorded `git_commit_sha` (`GSE294524` [`2`], `GSE129241` [`3`]): commit `548ad771` `limma_runner.py` hardcoded `~ 0 + condition` (`contrasts.fit` without `DesignResolver`), matching current `DesignResolver` (`~ condition`, zero blocking covariates; `formula_consistent_with_history == True`).
  - **Unavailable Execution Evidence:**
    - `runtime_per_contrast_design_formula_not_logged_in_manifest_or_csv` (`271/271`): neither `deseq2_results.csv`, `run_manifest.json`, nor `execution.log` persisted the exact per-contrast R formula string at runtime.
    - `git_commit_sha_missing_in_run_manifest` (`GSE63935`, `132/271` comparisons): `historical_reconstruction_status = UNAVAILABLE_MISSING_GIT_SHA`, `formula_consistent_with_history = None`.
    - `run_dir_canonical_metadata_missing_fell_back_to_repo_data_metadata` (`GSE187006` [`2`], `GSE63935` [`132`], `GSE129241` [`3`]).
- **Bulk RNA-seq (`264` comparisons across `21` datasets):** All `264` matched exact `GSM` sample pairings, `DesignResolver` `ELIGIBLE` status, single organoid model per contrast, and appropriate design formulas (`~ condition` or `~ biological_source + condition`), classified as **`VALID_WITH_DOCUMENTED_LIMITATIONS`** due to documented study constraints:
  - Unreported batch metadata in source GEO deposits (`unreported_batch_cannot_exclude_batch_effect`, all `264`).
  - Low biological replication (`n <= 2` in `187` bulk comparisons, including `GSE63935` `2v4` [`132`]).
  - Fractional/estimated counts rounded before DESeq2 (`GSE166297`, `GSE171566`, `GSE324518`, `GSE335920`, `GSE222509`; sensitivity analysis recommended).
  - Combination/mixture exposures (`19` comparisons excluded from single-chemical pooling).
  - Unavailable `exposure_duration` in source metadata (`GSE63935` [`132`], `GSE129241` [`3`]).
- **Single-Cell Pseudobulk (`7` comparisons across `5` datasets: `GSE186814` [1], `GSE286054` [1], `GSE316010` [1], `GSE252522` [2], `GSE241071` [2]):** All `7` traced via `pb_<GSM_ID>_...` back to original `GSM` sample IDs with **`gsm_pairing_exact_match == True`** (`7/7`) and `DesignResolver` `ELIGIBLE` (`~ condition`, replicate counts `2v2`, `6v8`, `6v6`, `4v4`, `4v4`, `3v3`, `3v3`).
- **Comparisons Requiring Statistical Recalculation:** **0 / 271**.

---

## 3. Versioned Artifact Repair, Inventory & Numerical Equivalence (`outputs/repaired_v2/`)

All **26/26** runs in `outputs/repaired_v2/<RUN_ID>/` pass strict required-column numerical equivalence (`numerically_equivalent == True`), full-row metadata integrity (`0` mismatches across every row), and SHA-256 checksum verification in `numerical_equivalence_report.json` and the corrected artifact inventory ([corrected_v2_artifact_inventory.json](file:///C:/Projects/DNT-Organoid-AI/docs/results/scientific_audit/corrected_v2_artifact_inventory.json), [corrected_v2_artifact_inventory.csv](file:///C:/Projects/DNT-Organoid-AI/docs/results/scientific_audit/corrected_v2_artifact_inventory.csv)), while preserving all original files in `outputs/runs/` untouched:
- **`deseq2_results.v2.csv`** (`7,671,191` rows verified across 26 runs, `0` ID/stat mismatches).
- **`condition_gene_response_registry.v2.csv`** (`7,671,191` rows verified across 26 runs, `0` ID/stat mismatches, `0` metadata mismatches; explicitly separates `exposure_age` and `collection_age`).
- **`chemical_gene_pathway_evidence.v2.csv`** (`37,458,028` rows verified across 26 runs — matching original `outputs/runs/*/chemical_gene_pathway_evidence.csv` `37,458,028` rows 1:1 with `0` row differences; note that the `37,973,498` figure in the `c195d69` text report was a `515,470`-row markdown reporting overcount relative to the actual `37,458,028` rows already recorded in `c195d69`'s `numerical_equivalence_report.json` files — `0` ID/stat mismatches across all 10 required statistical columns including `pathway_normalized_enrichment_score` and `pathway_adjusted_p_value`, `0` metadata mismatches).

---

## 4. Regression & Failure Testing Summary

- **All-Route E2E & Gate Suite ([test_metadata_integrity_e2e.py](file:///C:/Projects/DNT-Organoid-AI/tests/pipeline/test_metadata_integrity_e2e.py)):** **`6 passed in 71.88s`** covering `PROCESSED_EXPRESSION` (`limma-trend` R execution), `PUBLISHED_DEG` (`edgeR_qlf`), `RAW_COUNT` + `featureCounts` FASTQ-derived counts (`convert_featurecounts_to_matrix`), `SINGLE_CELL_PSEUDOBULK` (`evaluate_single_cell_qc` + `aggregate_pseudobulk` + `RAW_COUNT_PIPELINE`), deliberate metadata/confounding failures, failed Stage 8A QC blocking Stage 8D consumption, and ambiguous `contrast_id` rejection.
- **`limma_runner` Unit Suite ([test_limma_runner.py](file:///C:/Projects/DNT-Organoid-AI/tests/differential_expression/test_limma_runner.py)):** **`9 passed`**.
- **Full Repository Suite (`pytest -q`):** Executed against the final committed revision on `integration/consolidated-pipeline` (see final acceptance response for exact post-commit pass/skip/fail counts).
