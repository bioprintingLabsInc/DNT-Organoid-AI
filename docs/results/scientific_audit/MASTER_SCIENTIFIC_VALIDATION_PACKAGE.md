# Master Scientific Verification & Validation Package

**Baseline Software Commit:** `2fc3c61d48b2d8894f5c75b09bf6796754b47179` (`feat/universal-stage8-storage-checkpoint-fixes`)  
**Regression Baseline:** `829 passed, 9 skipped, 1 warning, 13 subtests passed, 0 failed` (`1460.82s`)  
**Master Register:** [MASTER_SCIENTIFIC_VALIDATION_REGISTER.csv](file:///C:/Projects/DNT-Organoid-AI/docs/results/scientific_audit/MASTER_SCIENTIFIC_VALIDATION_REGISTER.csv) (`19` requirements across Levels 1–5: `16 PASS`, `2 PASS_WITH_LIMITATIONS`, `1 PENDING`)  
**AI/ML Training Status:** Held (Stages 9–12 not initiated pending independent review).

---

## 1. Standalone Scientific Algorithm Benchmarks (Level 2)

| Requirement | Algorithm / Scope | Standalone Reference | Numerical Acceptance Criteria | Observed Result | Decision |
| :--- | :--- | :--- | :--- | :--- | :--- |
| `L2-01` | `DESeq2` Wald (raw integer counts) | Frozen R `DESeq2` baseline | `r >= 0.9999` | Preserved in baseline acceptance suite | `PASS` |
| `L2-02` | `limma_voom_mor_v1` (`GSE222509`, `24,918` genes) | Standalone R `DESeq2::estimateSizeFactorsForMatrix` + `limma::voom` | `r >= 0.9999`, `Jaccard = 1.0` | `r(log2FC) = 1.000000`, `r(t) = 1.000000`, `max_diff = 5.0e-5`, `Jaccard = 1.0`, `dir = 1.0` | `PASS_WITH_LIMITATIONS` |
| `L2-02b` | Salmon `EffectiveLength` sensitivity (`GSE222509`, `24,753` genes) | `tximport`-style `lengthScaledTPM` (`TPM * mean(EffectiveLength)`) + `limma_voom_mor_v1` | `r(log2FC) >= 0.90`, `dir_conc = 1.0` | `r(log2FC) = 0.9766`, `rho = 0.9397`, `r(t) = 0.8840`, `dir_conc = 1.0000`, `Jaccard = 0.3681` (`4,562` vs `2,024` DEGs) | `PASS_WITH_LIMITATIONS` |
| `L2-03` | `limma-trend` (`GSE187006`, `2` contrasts, `15,004` genes) | Standalone R `limma::lmFit` + `eBayes(trend=TRUE, robust=TRUE)` | `r >= 0.999`, `dir_conc = 1.0` | `U1M`: `r_lfc = 0.999988`, `r_t = 0.999786`, `Jaccard = 0.9795`, `dir = 1.0`; `U2F`: `r_lfc = 0.999955`, `r_t = 0.999343`, `Jaccard = 0.9452`, `dir = 1.0` | `PASS` |
| `L2-04` | Stage 8B Co-expression (`60` genes × `14` samples) | Standalone `scipy.stats.spearmanr` + BH `false_discovery_control` | Exact edge count & `max_diff < 1e-12` | `pipe_edges = 467 == ref_edges = 467`, `max_abs_diff = 0.0` | `PASS` |
| `L2-05` | Stage 8C Preranked GSEA (`GSE275931`) | Standalone R `clusterProfiler::gseGO` & `GSEA` (`fgsea`) | `r(NES) >= 0.9999`, exact term counts | GO BP: `4,701/4,701` shared (`r_nes = 1.000000`, `max_diff = 5e-5`); KEGG: `337/337` shared (`r_nes = 1.000000`, `max_diff = 5e-5`) | `PASS` |

![Algorithm Benchmarks vs Standalone References](file:///C:/Projects/DNT-Organoid-AI/docs/results/scientific_audit/plots/fig1_algorithm_benchmarks.png)

![Fractional Sensitivity 62 Comparisons](file:///C:/Projects/DNT-Organoid-AI/docs/results/scientific_audit/plots/fig2_fractional_sensitivity_62_comparisons.png)

---

## 2. Explicit Distinction: Sample Identity vs. Metadata Verification & Ingestion vs. Biological Reproduction

These validation activities are strictly separated and **not** classified as equivalent:
1. **Sample Identity Verification (`L1-01`, `PASS`) vs. Complete Experimental Metadata Verification (`L1-02`, `PASS`):**
   - `L1-01` verifies non-empty sample identifiers (`pipeline_gsm_samples > 0`) and raw supplementary file provenance against live NCBI GEO SOFT records (`26/26` studies, including `GSE232218` `15/15` and `GSE166297` `88/88`).
   - `L1-02` verifies complete experimental metadata (conditions, exposures, biological replicates, covariates, and `n >= 2` replication) via Stage 3 `MetadataValidator` and Stage 3B `MetadataIntegrityChecker` (noting `GSE232218` and `GSE166297` are legacy Wave 1 runs without `canonical_metadata.json`).
2. **External Published DEG Ingestion (`L4-01`, `PASS`):** Verifies lossless schema parsing, gene harmonization, and zero-fabrication preservation of an external publication's pre-computed statistics (`GSE228926` `PMID: 40312467`, `W_un_W_mmp9`, `272` harmonized genes, `max_diff = 0.0` across `259` matched symbols). Does not independently re-verify the publication's statistical model.
3. **Actual Reproduction of Published Biological Findings (`L4-03`, `PASS_WITH_LIMITATIONS`):** Independently executes `DESeq2` (`FDR < 0.05` preserved without threshold tuning) on the raw integer counts of `GSE228926` Table 5 (`W_mmp9` `n=3` vs `W_un` `n=4`, `241` shared genes) with explicit treatment-control direction harmonization (negating publication `W_un_W_mmp9 = log2(W_un / W_mmp9)` to match `W_mmp9 / W_un`):
   - **Harmonized Signed Concordance:** `signed r(log2FC) = +0.999667`, `signed rho(log2FC) = +0.999475`, `100.0%` (`17/17`) directional concordance on shared significant DEGs (`80.91%` across all `241` genes).
   - **Restricted 273-Gene Subset Limitations:** Supplementary Table 5 contains only `273` pre-selected genes rather than the full transcriptome, altering `DESeq2` empirical Bayes dispersion shrinkage and Benjamini-Hochberg multiplicity (`18` vs `42` DEGs at `FDR < 0.05`) — retained honestly without tuning thresholds.

## 3. Production `GSE63935` Completion & `GSE210682` Colab Status

- **`GSE63935` Production Completion (`L4-02`, `PASS`):** Resumed `124` verified Stage 8C checkpoints and executed the `6` remaining contrasts (`RUN_20261209_180407_GSE63935_COMPLETE_0d981142`):
  - **Stage 8C:** `PASSED` (`130/130` eligible contrasts completed, `124` resumed, `0` failed, `654,366` GO BP pathways, `45,237` KEGG pathways, `2,446,340` eligible gene evaluations).
  - **Stage 8D:** `PASSED` (`16,528,126` compound-gene-pathway evidence records, `is_qc_valid = True`, `retain_per_contrast_stage8d_csvs = False`).
  - **Blocked Comparisons:** The `2` under-replicated comparisons remain excluded as `NEEDS_REVIEW`.
- **`GSE210682` Colab FASTQ Status (`L3-05`, `PENDING`):** `12/14` sample checkpoints (`GSM6435443`–`GSM6435454`, latest `2026-12-08 15:13:55`) are synced on Google Drive (`G:\My Drive\DNT_Organoid_AI_Persistence\gse210682\checkpoints`); `2` samples (`GSM6435455`, `GSM6435456`) remain unfinished in Colab (`counts/` empty). Downstream Stages 6–8D remain `PENDING` until those 2 Colab samples complete.

---

## 4. Observed Discrepancies, Verified Fixes & Scientific Justifications

1. **`GSE222509` Salmon `EffectiveLength` & `tximport` Evaluation ([gse222509_tximport_evaluation.json](file:///C:/Projects/DNT-Organoid-AI/docs/results/scientific_audit/evidence/gse222509_tximport_evaluation.json)):** `GSE222509_RAW.tar` `.sf.gz` files contain transcript-level `EffectiveLength`, `TPM`, and `NumReads`. Across `23,286` expressed genes, **`50.7%` (`11,805` genes) exhibit cross-sample `EffectiveLength` CV `> 10%`** (median CV `10.3%`, 90th percentile `38.4%`). Evaluating `tximport`-equivalent `DESeq2(normMatrix = avgTxLength)` vs. `lengthScaledTPM` (`r_stat = 0.9614`, `r_log2fc = 0.9382`) and vs. unadjusted gene-summed `NumReads` (`r_stat = 0.8342`, `r_log2fc = 0.9086`, `Jaccard = 0.4596`, `4,558` vs `5,611` DEGs) confirms that omitting `EffectiveLength` materially degrades statistic agreement. Therefore, **`GSE222509` gene-summed `NumReads` is NOT accepted for AI/ML training** and is marked `CORRECTION_REQUIRED` in [FINAL_271_COMPARISON_ACCEPTANCE_REGISTER.csv](file:///C:/Projects/DNT-Organoid-AI/docs/results/scientific_audit/FINAL_271_COMPARISON_ACCEPTANCE_REGISTER.csv) until recomputed with `tximport` `avgTxLength` offset.
2. **Stage 8B Negative Log-Transformed Expression Handling (`within_study.py` + `orchestrator.py`, Verified):** Added `allow_negative_log_values: bool = False` in [within_study.py](file:///C:/Projects/DNT-Organoid-AI/src/features/coresponse/within_study.py) and passed `allow_negative_log_values=(expr_scale_note == "processed_already_log_transformed")` in [orchestrator.py](file:///C:/Projects/DNT-Organoid-AI/src/pipeline/orchestrator.py#L1969-L1974), so negative `log2(FPKM)` values (e.g., `GSE187006` `-2.9446` for `0 < FPKM < 1`) are gated on genuine scientific eligibility (`n >= 10`, homogeneous arm) rather than falsely failing scale checks.
3. **Windows CRLF vs. LF `ranks_sha256` Fix (`r_bridge.py:92`, Verified):** Updated [r_bridge.py](file:///C:/Projects/DNT-Organoid-AI/src/features/pathway/r_bridge.py#L92) to open `ranks.tsv` with `newline="\n"` so `execute_preranked_gsea_r` SHA-256 matches `compute_ranked_genes_sha256` on Windows. Verified alongside the Stage 8B fix in [test_stage8_universal_corrections.py](file:///C:/Projects/DNT-Organoid-AI/tests/pipeline/test_stage8_universal_corrections.py) (`11 passed in 118.49s`).
4. **9 Skipped Tests & 1 Warning on Baseline `2fc3c61`:** All `9` skipped tests require optional local pilot artifacts (`GSE232218`, `GSE187006` pilot CSVs/JSONs); the `1` warning is a benign third-party `scipy.io.mmread` `DeprecationWarning` ([reader.py](file:///C:/Projects/DNT-Organoid-AI/src/single_cell/reader.py#L242)).
