# Final Pre-Training Pipeline Readiness Register (Stages 1–8E)

**Branch:** `feat/gse222509-tximport-correction` (includes merged `stage8e-implementation-freeze-v1` at `6629eca`)  
**Cohort Scope:** `26` processed datasets, `271` evaluated comparisons (`250` active: `33` `ACCEPT` + `217` `ACCEPT_WITH_LIMITATIONS`; `19` `EXCLUDE_FROM_SINGLE_CHEMICAL_POOLING`; `2` `NEEDS_REVIEW`), `115` unique candidate chemicals; `GSE210682` `PENDING` (`12/14` Colab samples).

## 1. Stage-by-Stage Readiness Summary

| Stage | Status | Key Quantitative Evidence | Governance / Freezing Status |
|---|---|---|---|
| **Stages 1–5** (Routing & Ingestion) | **READY** | All 6 routes (`RAW_READ_PIPELINE`, `BULK_RAW_COUNT_PIPELINE`, `ESTIMATED_FRACTIONAL_COUNT_PIPELINE`/tximport, `PROCESSED_EXPRESSION_PIPELINE`, `DIFFERENTIAL_EXPRESSION_PIPELINE`, `SINGLE_CELL_COUNT_PIPELINE`) map to canonical `ENSG...` IDs & metadata schemas. | `GSE210682` FASTQ pending (`12/14` samples). |
| **Stages 6–7** (Normalization & DE) | **READY (Pending Statistical Sign-Off)** | `137` `limma_trend`, `133` `deseq2_wald`, `1` `deseq2_tximport_wald`. `44` fractional comparisons reviewed individually (`10` concordant/null, `34` pending primary method sign-off). | `GSE63935` Day 16 Cytarabine & Arsenic remain `NEEDS_REVIEW`; `GSE222509` pending review. |
| **Stage 8A** (Condition Registry) | **READY** | `condition_gene_response_registry.csv` generated & SHA-256 verified for all `26` datasets. | Canonical input for Stages 8B, 8D, and future modeling. |
| **Stage 8B** (Co-Response & Reference Networks) | **VALIDATED (Pending Approval)** | Full-universe BH FDR (`M=1,999,000`, `scipy` `max_fdr_diff <= 6.94e-18`), chemical-collapsed gating (`min_chemicals=8`), shared-control centering (`Jaccard = 1.0`), 5x80% bootstrap (`GSE63935`: `0.5180`, `GSE213302`: `0.4079`), `80/20` zero-leakage isolation, and `run_governed_pipeline` frozen projection (`relearned=False`). | `150` `VALIDATED_PENDING_APPROVAL_CROSS_CONDITION_TRAINING_ONLY`, `10` `BLOCKED_REPEATED_CHEMICAL_DEPENDENCE` (`GSE166297`), `108` `BLOCKED_SCIENTIFIC_INELIGIBLE`, `3` `QUARANTINED_EXCLUDED` (`GSE232218`). |
| **Stage 8C** (GO BP & KEGG GSEA) | **READY** | Checkpoint-verified recovery completed for all `250` active comparisons (`GSE63935` `130/130`, `GSE213302` `20/20`, `GSE129241` `3/3` GO BP). | Standalone reference GSEA validated. |
| **Stage 8D** (Compound–Gene–Pathway Evidence) | **READY** | Storage-optimized combined CSVs + Google Drive `Scientific_Review` readable files linked in [DNT_Active_Scientific_Review.xlsx](https://docs.google.com/spreadsheets/d/1LK1YdnZJ8KVRleSxbw2iauutszRvDu29/edit). | Complete for all `250` active comparisons. |
| **Stage 8E** (Chemical Characterization) | **DEFERRED TO MILESTONE 2 (Preserved)** | Merged cleanly from `stage8e-implementation-freeze-v1` (`6629eca`); mandatory quarantine loader `load_stage8e_model_features` blocks unverified/quarantined chemicals; `10/10` Stage 8E tests pass. | Preserved intact; chemical descriptors, fingerprints, and characterization features are **excluded** from Milestone 1 transcriptomics-only training. |
| **Regulatory DNT Labels** (`115` Chemicals) | **PENDING APPROVAL** | Round 1 + Round 2 WoE completed (`41` `RETAIN_POSITIVE`, `24` `RETAIN_NEGATIVE`, `5` `RETAIN_AMBIGUOUS`, `24` `RETAIN_UNLABELED` w/ `4` circular exclusions, `16` `PROPOSED_AMBIGUOUS`, `5` `PROPOSED_POSITIVE`). | All `115` marked `PENDING_SCIENTIFIC_APPROVAL`. |

## 2. Training vs. Prediction Consistency Across Input Formats
- Every supported input route outputs canonical Stage 7B/8A tables keyed by `canonical_ensembl_gene_id` (`ENSG...`) and `contrast_id`.
- During future user-facing prediction:
  - **Stage 8B:** `AnalysisRunConfig(..., frozen_coresponse_network=...)` projects responsive genes onto the frozen training network (`relearned = False`).
  - **Stage 8E:** `load_stage8e_model_features(...)` enforces `model_input_allowed = True` and `scientific_feature_eligibility = ELIGIBLE` without bypass.

## 3. Remaining Blockers vs. Optional Improvements
- **Mandatory Pre-Training Blockers (Must Complete Before Stages 9–12):**
  1. Independent scientific sign-off by Dr. Lee & Dr. Pranav on: (a) `115`-chemical regulatory DNT labels, (b) `34` DEG-divergent fractional-count comparisons (`limma_voom_mor_v1` vs `deseq2_wald`), (c) `GSE222509` `deseq2_tximport_wald`, and (d) `150` Stage 8B cross-condition comparisons.
  2. Freeze the approved training cohort and implement the Stage 9–12 unified inference wrapper (freezing training gene universe, scalers/imputers, and model weights alongside Stage 8B/8E frozen artifacts).
- **Optional Improvements (Non-Blocking):**
  1. Complete the `2` remaining `GSE210682` FASTQ samples on Google Colab (`12/14` done).
  2. Computational cell-type annotation for the `5` scRNA-seq `.h5ad` datasets (`7` comparisons).
  3. Additional experimental-form verification for quarantined Stage 8E chemicals.
