# GSE222509 Transcript-Length-Aware Scientific Correction Report (NIH Review Package)

**Branch:** `feat/gse222509-tximport-correction` (branched from validated baseline `cdf9a12b88dcf18ec1016bb4893712defcfe2d69`)  
**Corrected Run ID:** `RUN_20261210_203516_GSE222509_TXIMPORT_09dc293d`  
**Training Eligibility Status:** **`CORRECTION_REQUIRED` (Held Pending Independent Scientific Review)** — not automatically promoted to training-eligible.  
**Historical Runs Preserved:** `RUN_20261202_210500_GSE222509_ee5690c5` and `RUN_20261208_205334_GSE222509_d0d5bb6b`.

---

## 1. Original Limitation & Scientific Rationale for Correction

In `GSE222509` (human cortical organoids exposed to `200.0 ug/mL` Valproic Acid [`GSM6925118`–`GSM6925120`] vs. control [`GSM6925115`–`GSM6925117`], `~ condition`), original GEO raw files (`GSE222509_RAW.tar`) are Salmon transcript-level quantifications containing `Name`, `Length`, `EffectiveLength`, `TPM`, and `NumReads`.

- **Original Limitation:** Summing transcript `NumReads` to gene level without incorporating transcript `EffectiveLength` ignores sample-specific isoform-length and fragment-length bias. Across `23,286` expressed genes in `GSE222509`, **`50.7%` (`11,805` genes) exhibit cross-sample `EffectiveLength` CV `> 10%`** (median CV `10.3%`, 90th percentile `38.4%`).
- **Scientific Rationale:** Without `EffectiveLength` normalization offsets, gene-summed `NumReads` `limma_voom_mor_v1` achieved only `r(stat) = 0.8348` and `Jaccard = 0.4604` against `tximport`-aware `DESeq2` modeling, making it unsuitable for automated AI/ML training.

---

## 2. Mathematical Methodology & Software Provenance

- **Software Environment:** `R 4.4.3`, `Bioconductor 3.20`, **`tximport 1.34.0`**, **`DESeq2 1.46.0`**, `clusterProfiler 4.14.6`.
- **Transcript-to-Gene Compatibility (All 6 Samples Audited):** Across all 6 Salmon `quant.sf` files (`GSM6925115`–`GSM6925120`), **`236,187 / 236,187` (`100.00%`)** transcripts mapped cleanly to `data/references/ensembl_transcript_to_gene.tsv` (`ignoreTxVersion = TRUE`) with **`0` ambiguous (duplicated) transcript mappings** (`docs/results/scientific_audit/evidence/gse222509_6sample_tx2gene_audit.json`). `scripts/r/run_tximport_deseq2.R` enforces `any(duplicated(tx2g$TXNAME))` rejection and verifies per-sample transcript overlap across every input file.
- **Statistical Model (`deseq2_tximport_v1`):**
  1. `tximport::tximport(files, type = "salmon", tx2gene = tx2g, ignoreTxVersion = TRUE, countsFromAbundance = "no")` imports unrounded transcript `NumReads` and computes abundance-weighted gene-by-sample average transcript lengths (`avgTxLength`).
  2. `DESeq2::DESeqDataSetFromTximport(txi, colData = samples, design = ~ condition)` computes sample- and gene-specific normalization factors combining sequencing depth with centered `avgTxLength / exp(rowMeans(log(avgTxLength)))`.
  3. Low-count filtering retains genes with `counts >= 10` in at least `min(n_ctrl, n_trt) = 3` samples (`24,950` evaluated genes out of `60,231` in `txi`; `35,281` low-count genes excluded).
  4. Wald test contrast `treatment vs control` evaluated at **`FDR < 0.05` without arbitrary fold-change thresholds**, yielding **`5,613` significant DEGs**.

---

## 3. Independent Validation Against Prior Benchmarks

| Comparator Method | Shared Genes (`valid padj`) | `r(log2FC)` | `rho(log2FC)` | `r(stat)` | `r(padj)` | `tximport` DEGs (`FDR<0.05`) | Comparator DEGs (`FDR<0.05`) | DEG Overlap (`Jaccard`) | Shared DEG Dir Concordance |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `tximport`-equiv `DESeq2` (`normMatrix = avgTxLength`) | 24,383 | **0.9998** | **1.0000** | **0.9999** | **0.9999** | 5,611 | 5,612 | 5,568 (`0.9846`) | **1.0000** |
| `lengthScaledTPM` + `limma_voom_mor_v1` | 24,210 | 0.9380 | 0.9360 | 0.9618 | 0.8917 | 5,591 | 2,023 | 2,005 (`0.3575`) | **1.0000** |
| Gene-summed `NumReads` + `limma_voom_mor_v1` | 24,358 | 0.9085 | 0.8645 | 0.8348 | 0.6348 | 5,612 | 4,558 | 3,206 (`0.4604`) | 0.9991 |

![GSE222509 tximport Validation Comparison](file:///C:/Projects/DNT-Organoid-AI/docs/results/scientific_audit/plots/fig3_gse222509_tximport_validation.png)

---

## 4. Applicable Downstream Stages (`RUN_20261210_203516_GSE222509_TXIMPORT_09dc293d`)

- **Stage 8A (Condition-Gene Response Registry):** `PASSED` (`24,950` records, `is_qc_valid = True`, `analysis_method = deseq2_tximport_wald`).
- **Stage 8B (Within-Study Co-Response Network):** `BLOCKED` (`BLOCKED_INSUFFICIENT_CONTRASTS` — single contrast dataset).
- **Stage 8C (GO BP & KEGG GSEA):** `PASSED` (`1/1` contrast completed, `0` failed, `4,715` GO BP pathways, `343` KEGG pathways, `24,390` eligible gene universe).
- **Stage 8D (Compound–Gene–Pathway Evidence):** `PASSED` (`129,633` evidence records, `pathway_evidence_status = AVAILABLE`, `is_qc_valid = True`).

---

## 5. Implementation Scope, Safeguards & Review Gate

- **Route Scope (Dataset-Specific / Standalone vs. Universal):** This implementation (`scripts/r/run_tximport_deseq2.R`, `src/differential_expression/tximport_deseq2_runner.py`, and `scripts/validation/run_gse222509_tximport_pipeline.py`) is a **validated dataset-specific / standalone Salmon `tximport` + `DESeq2` route**. It is **not yet integrated into `src/pipeline/orchestrator.py`** for universal automatic ingestion across arbitrary datasets.
- **Metadata & Eligibility Safeguards:** `tximport_deseq2_runner.py` enforces `DesignResolver` eligibility (`ContrastStatus.ELIGIBLE`) before R execution so unresolved or under-replicated designs cannot bypass eligibility gates, and does **not** inject synthetic `"B1"`/`"S1"` defaults for missing `batch` or `biological_source` metadata (raising an error if required by the design formula).
- **Stage 8A QC Gate:** `run_gse222509_tximport_pipeline.py` propagates `qc_8a.is_valid` strictly (`PASSED` vs `FAILED`) and halts before Stage 8D if Stage 8A QC fails.
- **Governed Supersession:** `RUN_20261210_203516_GSE222509_TXIMPORT_09dc293d` supersedes historical `RUN_20261202_210500_GSE222509_ee5690c5` in [FINAL_271_COMPARISON_ACCEPTANCE_REGISTER.csv](file:///C:/Projects/DNT-Organoid-AI/docs/results/scientific_audit/FINAL_271_COMPARISON_ACCEPTANCE_REGISTER.csv) and `docs/results/scientific_audit/evidence/gse222509_supersession_record.json` (while historical artifacts remain preserved on disk).
- **Biological Replication:** `n = 3` treatment vs `n = 3` control (`3v3`), retained under `ACCEPT_WITH_LIMITATIONS` criteria once approved.
- **Stage 8B Eligibility:** Single-contrast design cannot support within-study co-expression network learning.
- **Review Gate:** `GSE222509` remains marked **`CORRECTION_REQUIRED`** in [FINAL_271_COMPARISON_ACCEPTANCE_REGISTER.csv](file:///C:/Projects/DNT-Organoid-AI/docs/results/scientific_audit/FINAL_271_COMPARISON_ACCEPTANCE_REGISTER.csv) pending independent scientific review of `RUN_20261210_203516_GSE222509_TXIMPORT_09dc293d`.
