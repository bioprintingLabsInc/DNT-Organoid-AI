# GSE129241 GO Biological Process Recovery & Validation Report

**Date (UTC):** 2026-12-16  
**Branch:** `feat/gse222509-tximport-correction`  
**Original Run Preserved:** `outputs/runs/RUN_20261204_214650_GSE129241_28d28990` (and `G:\My Drive\DNT_Organoid_AI\historical\GSE129241\RUN_20261204_214650_GSE129241_28d28990\`)  
**Recovery Run:** `outputs/runs/RUN_20261216_183914_GSE129241_RECOVERY_2f10535b`

---

## 1. Root Cause Analysis

- `GSE129241` (Valproic Acid `1000.0 µM` vs Control at Day 1, Day 21, and Day 50–56; `22,197` Entrez-mapped genes per contrast) was originally processed on **2026-12-04** (`RUN_20261204_214650_GSE129241_28d28990`, commit `548ad77`).
- Each contrast contains `3,713` exact `0.0` `wald_statistic` ties (`11,139` total across 3 contrasts).
- Commit `548ad77` predated the `DOSE:::gseaScores` zero-tie guard (`zero_idx` perturbation) introduced later in commit `bbe0819`. Without that guard, `clusterProfiler::gseGO` encountered `0/0 = NaN` in `DOSE:::gseaScores` when gene sets fell on `0.0` ties, returning `0` GO BP pathways (`EMPTY_NO_ENRICHMENT`), whereas KEGG (`1,044` rows = `348` per contrast) succeeded.
- Therefore, the empty `gsea_go_bp_results.csv` was a **computational tie-handling defect** (zero evaluated pathways), **not** a scientifically valid absence of enrichment.

---

## 2. Targeted Recovery & Preserved Stages

Using `src/pipeline/stage8_recovery.py::run_stage8_downstream_recovery` from the persisted Stage 7B (`deseq2_results.csv`) and Stage 8A (`condition_gene_response_registry.csv`) artifacts:
- **Untouched:** Stage 1–7 differential expression, Stage 8A registry, and Stage 8C KEGG (`1,044` rows; verified `0.0` max `NES` diff and `4.49e-9` max `padj` diff vs original).
- **Recovered Stage 8C GO BP (`pvalue_cutoff = 1.0`, `min_size = 15`, `max_size = 500`, `nperm_simple = 1000`, `seed = 42`):**
  - **Total GO BP rows:** `15,324` (`5,108` evaluated GO BP pathways per contrast)
  - **Significant GO BP pathways (`adjusted_p_value < 0.05`):**
    - Day 1 (`valproic_acid_1000.0uM_day_1`): **`487`**
    - Day 21 (`valproic_acid_1000.0uM_day_21`): **`205`**
    - Day 50–56 (`valproic_acid_1000.0uM_day_50_56`): **`129`**
- **Regenerated Stage 8D Evidence (`chemical_gene_pathway_evidence.csv`):**
  - Updated from `88,487` rows (KEGG-only) to **`437,388`** rows (`147,768` Day 1; `136,541` Day 21; `153,079` Day 50–56).

---

## 3. Independent Reference GSEA Validation

- Executed standalone `clusterProfiler::gseGO` (`org.Hs.eg.db`, `ont='BP'`, `minGSSize=15`, `maxGSSize=500`, `pvalueCutoff=1.0`, `nPermSimple=1000`, `eps=0`, `seed=42`) directly in R on `GSE129241` Day 1 ranks:
  - **Matched GO BP pathways:** `5,108 / 5,108` (`100%`)
  - **Max `NES` difference:** `0.005914`
  - **Max `p.adjust` difference:** `0.003033`
  - **Significant pathway overlap (`padj < 0.05`):** **`487 / 487` (`100%`)**

---

## 4. All-25-Dataset Header-Only Output Audit & Provenance Update

- **25-Dataset / 1,245-File Audit (`scientific_review_cloud_inventory.json`):**
  - **Total comparison-specific files audited:** `1,245` (`249` active comparisons × `5` analytical outputs)
  - **Header-only (`row_count == 0`) files:** **`0`**
  - **Files with `< 10` rows:** **`0`** (minimum observed row count across all `1,245` files is **`316`**)
  - **Conclusion:** `GSE129241` Stage 8C GO BP was the sole empty output across all `25` active datasets, caused by the pre-`bbe0819` zero-tie `NaN` failure (a computational defect, now resolved). No other dataset has missing or empty scientific outputs.
- **Provenance & Committed Artifacts:**
  - `FINAL_271_COMPARISON_ACCEPTANCE_REGISTER.csv`: Preserves upstream Stage 7B, Stage 8A, and KEGG `run_id = RUN_20261204_214650_GSE129241_28d28990`, and explicitly references `RUN_20261216_183914_GSE129241_RECOVERY_2f10535b` for recovered GO BP and Stage 8D results.
  - Recovery script: `scripts/recovery/recover_gse129241_go_bp.py`
  - Recovery manifest: `docs/results/scientific_audit/evidence/GSE129241_stage8_recovery_manifest.json`
  - Standalone validation & 25-dataset audit evidence: `docs/results/scientific_audit/evidence/GSE129241_standalone_gsea_validation.json`
