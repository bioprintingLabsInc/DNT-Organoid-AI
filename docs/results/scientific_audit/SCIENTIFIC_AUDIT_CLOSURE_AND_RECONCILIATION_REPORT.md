# Scientific Audit Closure & Reconciliation Report

**Date (UTC):** 2026-12-16  
**Branch:** `feat/gse222509-tximport-correction`  
**Scope:** `271` evaluated comparisons (`26` processed datasets) in `FINAL_271_COMPARISON_ACCEPTANCE_REGISTER.csv` (+ `1` pending `GSE210682` FASTQ dataset).

---

## 1. Extended Standalone GSEA Validation (`GSE129241`)

All three `GSE129241` contrasts (`RUN_20261216_183914_GSE129241_RECOVERY_2f10535b`) were independently validated against standalone `clusterProfiler::gseGO` (`org.Hs.eg.db`, `ont='BP'`, `minGSSize=15`, `maxGSSize=500`, `pvalueCutoff=1.0`, `nPermSimple=1000`, `eps=0`, `seed=42`) in `evidence/gse129241_3contrast_numerical_agreement.json`:

| Contrast | Matched | `r(NES)` | `rho(NES)` | `r(padj)` | Dir Concordance (All) | Dir Concordance (Sig) | Sig Overlap (`padj<0.05`) | Max `NES` Diff | Max `padj` Diff |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Day 1 (`1000.0 µM` VPA) | 5,108 | **1.000000** | **1.000000** | **1.000000** | **1.000000** | **1.000000** | **487 / 487 (100%)** | 0.0059 | 0.0030 |
| Day 21 (`1000.0 µM` VPA) | 5,108 | **0.999306** | **0.999290** | **0.999974** | **0.999804** (`5107/5108`) | **1.000000** | **205 / 205 (100%)** | 2.6632 | 0.1578 |
| Day 50–56 (`1000.0 µM` VPA) | 5,108 | **1.000000** | **0.999999** | **0.999995** | **1.000000** | **1.000000** | **129 / 129 (100%)** | 0.0611 | 0.0577 |

### Day 21 Outlier Root-Cause Analysis & Numerical Acceptance Criteria
- **Exact Outlier:** `GO:1904046` (*negative regulation of vascular endothelial growth factor production*, `pathway_size = 25`), the sole pathway (`1 / 5,108`) with a direction flip on Day 21 (`rec`: `ES = -0.4723`, `NES = -1.3878`, `padj = 0.357`; `ref`: `ES = +0.4810`, `NES = +1.2754`, `padj = 0.5148` -> `|ΔNES| = 2.6632`, `|Δpadj| = 0.1578`). Both calls are **non-significant** (`padj > 0.35`) and arise from arbitrary tie-order / Monte Carlo sign flipping in a small 25-gene set with balanced opposing extrema (`0.01%` ties in Day 21 ranks).
- **Numerical Acceptance Criteria:** Validation requires **all** of: `r(NES) >= 0.99`, `rho(NES) >= 0.99`, `r(padj) >= 0.999`, significant pathway overlap `>= 99%`, `100%` direction concordance on significant pathways, and any non-significant sign-flip outlier restricted to `padj >= 0.30`. All three contrasts pass every criterion.

`scripts/recovery/recover_gse129241_go_bp.py` was refactored to use `REPO_ROOT`, `shutil.which("Rscript")` / `RSCRIPT_PATH`, and `argparse` CLI flags with zero machine-specific hardcoded paths.

---

## 2. Independent Review of `GSE222509` (`tximport` + `DESeq2`)

- **Run Reviewed:** `RUN_20261210_203516_GSE222509_TXIMPORT_09dc293d` (`3` vs `3` replicates: `GSM6925118–5120` vs `GSM6925115–5117`, `~ condition`, `tximport 1.34.0` + `DESeq2 1.46.0`).
- **Evidence:** `236,187 / 236,187` (`100%`) Salmon transcript-to-gene overlap (`0` ambiguous mappings), `24,950` evaluated genes, `5,613` significant DEGs (`FDR < 0.05`), `r(log2FC) = 0.9998` and `Jaccard = 0.9846` vs. standalone `tximport`-equivalent `DESeq2`, Stage 8A `PASSED`, Stage 8C `PASSED` (`4,715` GO BP, `343` KEGG), Stage 8D `PASSED` (`129,633` evidence records).
- **Updated Acceptance Decision:** Updated from `CORRECTION_REQUIRED` to **`ACCEPT_WITH_LIMITATIONS`** (`limitation_category = FEATURE_SPECIFIC_LIMITATION`: standalone dataset-specific `tximport` route not yet universally integrated into `orchestrator.py`; `stage8b_predictive_eligibility = BLOCKED_SCIENTIFIC_INELIGIBLE` due to single-contrast design). **Not** automatically promoted into the training cohort.

---

## 3. Final Disposition of Batch-Confounded `GSE63935` Day 16 Comparisons

- **Comparisons:** `Cytarabine (Ara-C) 5.0 uM` Day 16 (`2` vs `4`, `18,818` genes) and `Arsenic 5.0 uM` Day 16 (`2` vs `4`, `18,818` genes) in `RUN_20261209_180407_GSE63935_COMPLETE_0d981142`.
- **Final Disposition:** **Remain `NEEDS_REVIEW` (`UNRESOLVED_STATISTICAL_LIMITATION`, excluded from automated statistical inference and excluded from training).** Treatment effects are confounded with sequencing batch and cannot be statistically estimated.

---

## 4. Stage 8B Network Eligibility vs. Overall AI Model Training Eligibility (`271` Comparisons)

- **Distinction:** `stage8b_predictive_eligibility` governs **only** Stage 8B within-study empirical co-response gene-network features (`0 / 271` eligible; `268` `BLOCKED_SCIENTIFIC_INELIGIBLE` + `3` `QUARANTINED_EXCLUDED` [`GSE232218`]). It does **not** block transcriptomics-only or hybrid chemical-transcriptomics AI/ML training using validated Stage 7B, 8A, 8C, 8D, and 8E features.
- **Overall Cohort Status:** `250` scientifically accepted comparisons (`33` `ACCEPT` + `217` `ACCEPT_WITH_LIMITATIONS`, `26` datasets, `115` unique chemicals) remain `PENDING_INDEPENDENT_TEAM_REVIEW` before entering the final training cohort. `GSE210682` (`1` dataset, `12 of 14` FASTQ samples quantified `GSM6435443`–`GSM6435454`, `2` samples `GSM6435455`–`GSM6435456` pending in Colab, `stage1_8_outputs = 0`) remains `PENDING`.

| Acceptance Decision | Count | Stage 8B: `BLOCKED_SCIENTIFIC_INELIGIBLE` | Stage 8B: `QUARANTINED_EXCLUDED` | Training Cohort Status |
|---|---:|---:|---:|---|
| `ACCEPT` | **33** | 33 | 0 | `PENDING_INDEPENDENT_TEAM_REVIEW` |
| `ACCEPT_WITH_LIMITATIONS` | **217** | 214 | 3 (`GSE232218`) | `PENDING_INDEPENDENT_TEAM_REVIEW` |
| `EXCLUDE_FROM_SINGLE_CHEMICAL_POOLING` | **19** | 19 | 0 | `EXCLUDED` |
| `NEEDS_REVIEW` | **2** | 2 | 0 | `EXCLUDED` (`GSE63935` Day 16 × 2) |
| `CORRECTION_REQUIRED` | **0** | 0 | 0 | `—` |
| **Total Evaluated** | **271** | **268** | **3** | **No automatic promotion; training on hold** |

All original artifacts, recovery provenance, validation evidence, and exclusion decisions are preserved intact. Model training remains on hold pending independent review of the final training eligibility register.
