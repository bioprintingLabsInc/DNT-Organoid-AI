# Permanent Metadata Integrity & Historical Verification Acceptance Report

- **Branch:** `integration/consolidated-pipeline`
- **Baseline Commit:** `62a88c0` (also incorporating Colab recovery commit `49c0ea1` without interrupting `GSE210682` Colab execution)
- **Scope:** Unified canonical contrast-metadata architecture, Stage 3B/8A/8D integrity gates, independent 271-comparison statistical design verification, non-destructive `v2` Stage 7B/8A/8D artifact repair, and realistic end-to-end + deliberate-failure regression testing.

---

## 1. Root-Cause Resolution & Source-Code Changes

1. **Unified Contrast Metadata Extraction ([builder.py](file:///C:/Projects/DNT-Organoid-AI/src/response_builder/builder.py)):**
   - Added `extract_canonical_contrast_context(metadata, contrast_id=None)` reusing `extract_metadata_value` and `resolve_developmental_age`.
   - Extracts `biological_source_ids`, `organoid_context_ids`, `treatment_exposures` (preserving multi-chemical mixtures), `concentration_or_dose` + canonical unit, `exposure_duration` + canonical unit, `exposure_start_time_or_stage`, `washout_or_recovery_duration`, and **separately** preserves `developmental_age_or_stage_at_exposure` vs. `treatment_collection_age_or_stage` / `control_collection_age_or_stage` without substituting one for the other.
2. **Route Parity & Covariate Blocking ([limma_runner.py](file:///C:/Projects/DNT-Organoid-AI/src/differential_expression/limma_runner.py), [published_adapter.py](file:///C:/Projects/DNT-Organoid-AI/src/differential_expression/published_adapter.py), [router.py](file:///C:/Projects/DNT-Organoid-AI/src/routing/router.py)):**
   - Replaced duplicated metadata extractors in `limma_runner.py` and `published_adapter.py` with `extract_canonical_contrast_context`, populating `biological_source_ids`, `organoid_context_ids`, `exposure_start_time_or_stage`, `washout_or_recovery_duration`, and collection-age fields on `DifferentialExpressionContrastResult`.
   - Wired `DesignResolver.resolve(...)` into `limma_runner.py` and updated `execute_limma_trend_r` `coldata.tsv` generation so paired `biological_source` and `batch` blocking covariates and confounding blocks are enforced identically to DESeq2.
   - Preserved `published_analysis_method` and `published_test_statistic_type` in `published_adapter.py` and [orchestrator.py](file:///C:/Projects/DNT-Organoid-AI/src/pipeline/orchestrator.py#L716-L740) (never mislabeling published DEG results as `deseq2_wald`), and registered `published_*` keys in `_ROUTING_EXECUTION_KEYS`.
3. **`DesignResolver` Value-Record Hardening ([design.py](file:///C:/Projects/DNT-Organoid-AI/src/differential_expression/design.py)):**
   - Added `_clean_meta_str` using `extract_metadata_value` in `resolve_sample_biological_source`, `resolve_sample_batch`, and `DesignResolver.resolve` (`get_bio_rep`) so structured `value_record` dicts are unwrapped cleanly and `"unknown"`/`"missing_not_reported"`/`"not_applicable"` sentinels are ignored.
4. **Stage 8A Separate Ages & Integrity Gate Activation ([models.py](file:///C:/Projects/DNT-Organoid-AI/src/features/cross_study/models.py), [builder.py](file:///C:/Projects/DNT-Organoid-AI/src/features/cross_study/builder.py), [serialization.py](file:///C:/Projects/DNT-Organoid-AI/src/features/cross_study/serialization.py), [qc.py](file:///C:/Projects/DNT-Organoid-AI/src/features/cross_study/qc.py), [orchestrator.py](file:///C:/Projects/DNT-Organoid-AI/src/pipeline/orchestrator.py)):**
   - Added separate `exposure_age` and `collection_age` columns to `ConditionGeneResponseRecord` and `CANONICAL_LONG_COLUMNS` (no cross-substitution).
   - Wired `MetadataIntegrityChecker` as mandatory Stage `stage_3b_metadata_integrity` in `orchestrator.py`.
   - Extended `audit_registry_qc` to verify compound, dose/unit, duration/unit, `exposure_age`, `collection_age`, `model_type`, `cell_type`, `donor_id`, `cell_line`, `analysis_method`, and `test_statistic_type` against `contrasts` and `canonical_metadata`, failing `stage_8a_cross_study` when `not reg_qc.is_valid`.
   - Updated `stage_8d_evidence` in `orchestrator.py` to set `StageStatus.FAILED` whenever `all_qc_valid` is `False`.

---

## 2. Independent Verification of 26 Datasets & 271 Historical Comparisons

Executed [verify_and_repair_all_stages_v2.py](file:///C:/Projects/DNT-Organoid-AI/scripts/production/verify_and_repair_all_stages_v2.py) across all **26** datasets and **271** comparisons ([historical_271_design_verification.json](file:///C:/Projects/DNT-Organoid-AI/docs/results/scientific_audit/historical_271_design_verification.json), [historical_271_design_verification.csv](file:///C:/Projects/DNT-Organoid-AI/docs/results/scientific_audit/historical_271_design_verification.csv)):
- **Stage 8C Contrast Reconciliation:** **26/26** datasets (`All Stage 8C contrasts matched: True`), zero unmatched `contrast_id`s.
- **Bulk RNA-seq (`264` comparisons across `21` datasets):** All `264` matched exact `GSM` sample pairings, `DesignResolver` `ELIGIBLE` status, single organoid model per contrast, and appropriate design formulas (`~ condition` or `~ biological_source + condition`), classified as **`VALID_WITH_DOCUMENTED_LIMITATIONS`** due to documented study constraints:
  - Unreported batch metadata in source GEO deposits (`unreported_batch_cannot_exclude_batch_effect`, all `264`).
  - Low biological replication (`n <= 2` in `187` bulk comparisons, including `GSE63935` `2v4` [`132`]).
  - Fractional/estimated counts rounded before DESeq2 (`GSE166297`, `GSE171566`, `GSE324518`, `GSE335920`, `GSE222509`; sensitivity analysis recommended).
  - Combination/mixture exposures (`19` comparisons excluded from single-chemical pooling).
  - Unavailable `exposure_duration` in source metadata (`GSE63935` [`132`], `GSE129241` [`3`]).
- **Single-Cell Pseudobulk (`7` comparisons across `5` datasets: `GSE186814`, `GSE286054`, `GSE316010`, `GSE252522`, `GSE241071`):** All `7` passed `DesignResolver` (`ELIGIBLE`, `~ condition`, replicate counts `2v2`, `6v8`, `6v6`, `4v4`, `4v4`, `3v3`, `3v3`). The automated `gsm_pairing_exact_match` check flagged `False` solely because Stage 7B `deseq2_results.csv` records pseudobulk donor-aggregated IDs (`PB_*`) whereas `canonical_metadata.json` records raw GEO cell/sample `GSM*` IDs; replicate counts and condition pairings match (`0` mismatches).
- **Comparisons Requiring Statistical Recalculation:** **0 / 271**.

---

## 3. Versioned Artifact Repair & Numerical Equivalence (`outputs/repaired_v2/`)

All 26 runs in `outputs/repaired_v2/<RUN_ID>/` now contain non-destructive versioned artifacts with SHA-256 checksums and full row-by-row numerical equivalence verification in `numerical_equivalence_report.json` (preserving all original files in `outputs/runs/` untouched):
- **`deseq2_results.v2.csv`** (`7,671,191` rows verified, `0` ID/stat mismatches).
- **`condition_gene_response_registry.v2.csv`** (`7,671,191` rows verified, `0` ID/stat mismatches; now explicitly separates `exposure_age` and `collection_age`).
- **`chemical_gene_pathway_evidence.v2.csv`** (`37,973,498` rows verified across all 26 runs, `0` ID/stat mismatches; backfilled `exposure_age`, `collection_age`, `cell_type`, `donor_id`, `cell_line`, `analysis_method`, `test_statistic_type`).

---

## 4. Regression & Failure Testing Summary

- **Realistic E2E & Deliberate-Failure Suite ([test_metadata_integrity_e2e.py](file:///C:/Projects/DNT-Organoid-AI/tests/pipeline/test_metadata_integrity_e2e.py)):** **`3 passed in 44.82s`** (real `limma-trend` R execution with separate `exposure_age=None`/`collection_age="Day 21"` and combination exposures; `published_deg_table` preserving `edgeR_qlf`/`quasi_likelihood_f`; deliberate failure tests for missing replicate ID, age mismatch, donor confounding, batch confounding, technical replicate inflation, Stage 8A dose-unit/cell-line tampering, and Stage 8D invalid QC).
- **`limma_runner` Unit Suite ([test_limma_runner.py](file:///C:/Projects/DNT-Organoid-AI/tests/differential_expression/test_limma_runner.py)):** **`9 passed in 2.40s`**.
- **Full Repository Suite (`pytest -q`):** Executed prior to final `extract_canonical_contrast_context` singular-key fix (`806 passed, 9 skipped, 7 failed` — of which 5 were the singular-key `test_limma_runner.py` tests fixed and verified passing above, 1 was `test_g_frozen_pipeline_immutability` checking `git diff HEAD`, and 1 was `test_preflight_safeguards_memory_headroom_and_storage` failing on local `C:` free disk `< 100 GiB`).
