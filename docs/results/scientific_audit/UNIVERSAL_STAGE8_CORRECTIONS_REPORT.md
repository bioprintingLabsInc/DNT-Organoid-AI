# Universal Pipeline Corrections Report: Stage 8B, Stage 8C, Stage 8D, and Targeted GSEA Recovery

**Branch:** `feat/universal-stage8-storage-checkpoint-fixes`  
**Baseline Commit:** `59fc95762f838ca2a2b66082ca910b1690f7bd2c`  
**Scope:** Universal pipeline fixes across Stage 8B (co-response expression integration), Stage 8C (verified checkpoint/resume & `EMPTY_NO_ENRICHMENT` vs `ERROR` separation), Stage 8D (storage optimization with cryptographic & numerical equivalence), and targeted recovery planning for active `GSE63935` (`RUN_20261208_045655_GSE63935_53e3e750`) without interrupting `GSE210682` Colab processing or starting AI/ML training.

---

## 1. Stage 8D Storage Optimization & Equivalence

### Implementation
- Added `retain_per_contrast_stage8d_csvs: bool = True` to `AnalysisRunConfig` (`src/pipeline/models.py`) so standard single-/small-contrast runs retain individual files by default while large multi-contrast runs (such as `GSE63935`, 130 contrasts) can set `False` to eliminate ~12.61 GB of duplicate per-contrast CSVs.
- Implemented atomic `.tmp` write + rename for both per-contrast Stage 8D CSVs and the combined master `chemical_gene_pathway_evidence.csv` (`src/pipeline/orchestrator.py`).
- Before omitting or cleaning up per-contrast files, Stage 8D verifies each contrast's exact row count and SHA-256 checksum, then records per-contrast row counts, SHA-256 digests, and master CSV integrity metadata in `stage8d_evidence_integrity.json`.
- All historical artifacts (`outputs/runs/RUN_20261202_213655_GSE63935_9e2bbdec/`, `outputs/repaired_v2/`) remain untouched.

### Verification
- `test_stage8d_storage_optimization_numerical_equivalence` (`tests/pipeline/test_stage8_universal_corrections.py`): verified `retain_per_contrast_stage8d_csvs=False` omits `chemical_gene_pathway_evidence_*.csv` (0 files vs 2 files when `True`), writes `stage8d_evidence_integrity.json`, and produces a combined `chemical_gene_pathway_evidence.csv` that matches `retain_per_contrast_stage8d_csvs=True` row-for-row and value-for-value (`pandas.testing.assert_frame_equal`).

---

## 2. Stage 8B Permanent Correction & 26-Run Historical Audit

### Root Cause & Fix
- Previously, `src/pipeline/orchestrator.py` checked only `raw_matrix` when calling `analyze_within_study_coexpression`, causing `PROCESSED_EXPRESSION_PIPELINE` runs (`processed_dataset` present, `raw_matrix=None`) and `RAW_COUNT_PIPELINE` runs (`normalized.cohort_results` present) to fail with `"Expression matrix is empty"`.
- **Universal Fix (`src/pipeline/orchestrator.py`):**
  1. **Processed Expression Route:** Consumes `processed_dataset.matrix`; applies `np.log2(expr_df + 1.0)` when `not processed_dataset.provenance.is_log_transformed`, otherwise preserves existing log-scale (`processed_already_log_transformed`).
  2. **Raw Count / FASTQ / Pseudobulk Routes:** Consumes `normalized.cohort_results` (`cr.diagnostic_normalized_matrix` normalized via DESeq2 size factors) and applies `np.log2(norm_df + 1.0)` variance stabilization (`deseq2_size_factor_normalized_log2p1`).
  3. **Scientific Eligibility & Partition Isolation:** Preserves all homogeneous-condition (`ConditionId`) and biological-replicate (`N >= 10`) guards in `validate_coexpression_matrix_eligibility`, and enforces `training_chemical_ids` / `held_out_chemical_ids` filtering + `verify_partition_isolation` when training/held-out partitions are configured.

### 26-Run Historical Stage 8B Audit
| Study / Group | Input Route | Historical Stage 8B Outcome | Root Cause / Scientific Classification | Action Required |
| :--- | :--- | :--- | :--- | :--- |
| `GSE232218` | `BULK_RAW_COUNT_PIPELINE` | `PASSED` (`2000` genes, `15` samples, `601,882` edges) | Executed Nov 29 before the `Heterogeneous experimental conditions` guard was added and ingested unnormalized `raw_matrix` across 4 conditions. | Requires scientific qualification / invalidation as pooled multi-condition co-expression. |
| `GSE187006`, `GSE63935`, `GSE129241` | `PROCESSED_EXPRESSION_PIPELINE` | `BLOCKED` (`Expression matrix is empty`) | Blocked by the implementation defect (`raw_matrix=None`), **and** all 3 have heterogeneous conditions and `< 10` replicates per single arm. | Remains genuinely scientifically ineligible (`BLOCKED_HETEROGENEOUS_CONDITIONS`). |
| Remaining 22 runs | `BULK_RAW_COUNT_PIPELINE`, `SINGLE_CELL_OBJECT_PIPELINE` | `BLOCKED` | Genuinely scientifically blocked (`BLOCKED_INSUFFICIENT_CONTRASTS` or `BLOCKED_HETEROGENEOUS_CONDITIONS`). | No change needed. |

---

## 3. Stage 8C Verified Checkpoint & Resume + `L-741,626` Day 21 Timeout

### Stage 8C Checkpoint & Status Separation
- Updated `scripts/r/run_preranked_gsea.R`, `src/features/pathway/r_bridge.py`, `src/features/pathway/pipeline.py`, and `src/pipeline/orchestrator.py`:
  - Separates `go_status` and `kegg_status` into `OK`, `EMPTY_NO_ENRICHMENT`, or `ERROR` (including `ranks_sha256` and `kegg_rds_sha256` provenance).
  - Persists atomic `stage8c_checkpoints.json` after each contrast.
  - Added `resume_stage8c_from_dir: Path | None = None` to `AnalysisRunConfig`. Before skipping a contrast, Stage 8C verifies `status in ("COMPLETED_WITH_RESULTS", "COMPLETED_EMPTY_PATHWAYS")`, both `go_status` and `kegg_status` in `("OK", "EMPTY_NO_ENRICHMENT")`, matching `de_contrast_sha256`, `gene_reference_version`, `kegg_rds_sha256`, and output CSV existence, SHA-256, schema columns, `contrast_id` consistency, and exact row count. Any failed, tampered, or mismatched checkpoint triggers re-execution of only that contrast.

### `L-741,626 0.2 uM Day 21` Timeout Root Cause
- Inspection of `RUN_20261208_045655_GSE63935_53e3e750/deseq2_results.csv` showed:
  - `day_16`: `n=18,818`, `min=-23.01956254`, `max=30.09538195`, `zeros=2,438`, `abs>50=0`, `FDR<0.05=143`.
  - `day_21`: `n=18,818`, `min=-14.5010728`, `max=285.67266982`, `zeros=2,450`, `abs>50=14`, `FDR<0.05=14`.
- The extreme statistic skew (`14` DEGs with `|t| = 50..285.67` against `2,450` exact-zero ties) causes `fgseaMultilevel(eps=0.0)` adaptive multilevel splitting in `gseGO` to exceed the `1800s` contrast timeout. Targeted retry should run failed contrasts only with `timeout_seconds=3600`.

---

## 4. Safe Transition Strategy for Active `GSE63935` (`RUN_20261208_045655_GSE63935_53e3e750`)

- Do **not** interrupt `task-12889` prematurely while Stage 8C is making steady progress; every completed contrast's `gsea_go_bp_*.csv` and `gsea_kegg_*.csv` is already persisted on disk.
- Because `C:\` and `G:\` share the same physical disk, full duplicate Stage 8D storage (`12.612 GB` individual + `12.612 GB` master) would exceed remaining free space alongside `RUN_20261202_213655_GSE63935_9e2bbdec` (`28.218 GB`).
- **Recommended Transition Sequence:**
  1. Allow `task-12889` to finish or cleanly pause before Stage 8D / after Stage 8C.
  2. Run a targeted Stage 8C -> 8D resume on the updated branch (`retain_per_contrast_stage8d_csvs=False`, `timeout_seconds=3600`), reusing all verified `gsea_go_bp_*.csv` and `gsea_kegg_*.csv` artifacts from `RUN_20261208_045655_GSE63935_53e3e750`, retrying only `L-741,626 0.2 uM Day 21` (and any other failed contrast), and writing only the master `chemical_gene_pathway_evidence.csv` + `stage8d_evidence_integrity.json` (saving `12.612 GB`).
