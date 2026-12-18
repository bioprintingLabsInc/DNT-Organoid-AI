# Milestone 1 Scientific Closure & Training Eligibility Register

**Milestone 1 Scope:** **Transcriptomics-Only Pipeline (`Stages 1–8D`)**  
**Stage 8E Disposition:** **Deferred to Milestone 2** (integrated and preserved intact from `stage8e-implementation-freeze-v1` / `6629eca`; chemical descriptors, molecular fingerprints, and chemical characterization features are **excluded** from Milestone 1 model training).  
**Branch:** `feat/gse222509-tximport-correction`  
**Universal Safeguards:** Implemented [method_selector.py](file:///C:/Projects/DNT-Organoid-AI/src/differential_expression/method_selector.py), [run_edger_tmm.R](file:///C:/Projects/DNT-Organoid-AI/scripts/r/run_edger_tmm.R) (with [environment-r.yaml](file:///C:/Projects/DNT-Organoid-AI/scripts/r/environment-r.yaml)), and [preflight.py](file:///C:/Projects/DNT-Organoid-AI/src/pipeline/preflight.py) replicate/provenance checks. Prepared [TARGETED_REPROCESSING_MANIFEST_34_COMPARISONS.json](file:///C:/Projects/DNT-Organoid-AI/docs/results/scientific_audit/TARGETED_REPROCESSING_MANIFEST_34_COMPARISONS.json) (`34` comps) while preserving `GSE166297` (`10` comps) as `EXPLORATORY_ONLY`.

---

## 1. Final Scientific Recommendations (Using Existing Validation Evidence)

| Area | Scope | Computationally Validated Evidence | Final Recommendation | Approval Gate |
|---|---|---|---|---|
| **Fractional Counts (`44` comps)** | `GSE166297` (10), `GSE171566` (14), `GSE324518` (2), `GSE335920` (18) | Targeted audit ([FRACTIONAL_COUNT_44_COMPARISON_REVIEW.md](file:///C:/Projects/DNT-Organoid-AI/docs/results/scientific_audit/FRACTIONAL_COUNT_44_COMPARISON_REVIEW.md)): `GSE166297` is already `DESeq2`-normalized (`sizeFactors=1.0032`, `batch: run_1..run_6`) with `8` **technical replicates** (`N_bio=1`); `GSE171566` is unnormalized `Salmon 6.1`; `GSE324518` was rounded from `13.2%`-fractional `read_count_*`; `GSE335920` has `18` within-donor `2v2` contrasts (`0` cross-donor). | **`GSE166297` (`10`):** `limma-trend` (`robust=TRUE` resolved via `statmod`) + batch, **exploratory only — `EXCLUDE_FROM_SUPERVISED_TRAINING_TECHNICAL_REPLICATES_ONLY`**. **`GSE171566` (`14`):** definitive **`edgeR-TMM`** (pairwise deviation noted). **`GSE324518` (`2`) & `GSE335920` (`18`):** **`limma_voom_mor_v1`**. Regenerate **only after** approval. | **Requires Team Approval (`44` comps; `GSE166297` `10` excluded from training)** |
| **`GSE222509` (`1` comp)** | Valproic Acid `200.0 ug/mL` (`3v3`, `RUN_20261210_203516_GSE222509_TXIMPORT_09dc293d`) | `236,187 / 236,187` (`100%`) tx2gene mapping, `0` ambiguous transcripts; `24,950` genes, `5,613` DEGs (`FDR < 0.05`); `r(log2FC) = 0.9998`, `Jaccard = 0.9846` vs independent `tximport`-equiv `DESeq2`; `4,715` GO BP, `343` KEGG, `129,633` Stage 8D records ([GSE222509_TXIMPORT_SCIENTIFIC_CORRECTION_REPORT.md](file:///C:/Projects/DNT-Organoid-AI/docs/results/scientific_audit/GSE222509_TXIMPORT_SCIENTIFIC_CORRECTION_REPORT.md)). | Recommend **`ACCEPT_WITH_LIMITATIONS`** (limitations: standalone dataset-specific `tximport` route; Stage 8B blocked for single contrast). | **Requires Team Approval** |
| **Stage 8B (`150` cross-condition comps)** | `GSE63935` (130 comps / 66 chems), `GSE213302` (20 comps / 20 chems) | Full-universe BH FDR (`M = 1,999,000`, `scipy` `max_fdr_diff <= 6.94e-18`): `5,811` edges (`GSE63935`) & `6,188` edges (`GSE213302`); shared-control centering `Jaccard = 1.0`; 5x80% bootstrap stability `0.5180` (`GSE63935`) & `0.4079` (`GSE213302`); `80/20` zero-leakage partition isolation & frozen projection (`relearned = False`). | Recommend **`ELIGIBLE_WITH_LIMITATIONS_TRAINING_PARTITION_ONLY`** (limitations: shared-control dependence, moderate bootstrap Jaccard `0.4079–0.5180`, strict restriction to training partitions + frozen projection for inference). Remaining `121` comps stay excluded (`10` `BLOCKED_REPEATED_CHEMICAL_DEPENDENCE`, `108` `BLOCKED_SCIENTIFIC_INELIGIBLE`, `3` `QUARANTINED_EXCLUDED`). | **Requires Team Approval** |
| **Stage 8E (Chemical Features)** | `115` candidate chemicals (`6629eca`) | Merged cleanly (`10/10` tests pass); mandatory quarantine loader `load_stage8e_model_features` verified. | **Deferred to Milestone 2.** Preserved intact; **excluded** from Milestone 1 transcriptomics-only training. | Governance Confirmed |
| **Regulatory DNT Labels** | `115` chemicals (`250` active comps) | Round 1 + Round 2 WoE completed (`41` `RETAIN_POSITIVE`, `24` `RETAIN_NEGATIVE`, `5` `RETAIN_AMBIGUOUS`, `24` `RETAIN_UNLABELED` w/ `4` circular exclusions, `16` `PROPOSED_AMBIGUOUS`, `5` `PROPOSED_POSITIVE`). | All labels remain `PENDING_SCIENTIFIC_APPROVAL`. | **Requires Team Approval** |

---

## 2. Computationally Validated vs. Pending Research-Team Decisions

- **Computationally Validated & Reproducible (No Further Re-Analysis Needed Unless Method Changed):**
  - Stages 1–8D software pipeline (`54 passed, 2 skipped` in final regression suite).
  - `250` active comparisons (`33` `ACCEPT` + `217` `ACCEPT_WITH_LIMITATIONS`), `19` `EXCLUDE_FROM_SINGLE_CHEMICAL_POOLING`, `2` `NEEDS_REVIEW` (`GSE63935` Day 16 Cytarabine & Arsenic).
  - Stage 8C GO BP & KEGG GSEA and Stage 8D evidence integration across all `250` active comparisons, plus Google Drive `Scientific_Review` readable files and [DNT_Active_Scientific_Review.xlsx](https://docs.google.com/spreadsheets/d/1LK1YdnZJ8KVRleSxbw2iauutszRvDu29/edit).
  - `GSE222509` `tximport` + `DESeq2` numerical benchmark (`r = 0.9998`, `Jaccard = 0.9846`).
  - Stage 8B full-universe BH FDR, chemical-collapsed gating, shared-control centering (`Jaccard = 1.0`), partition isolation, and frozen projection.
  - Stage 8E (`6629eca`) preserved and deferred to Milestone 2.

- **Pending Research-Team Approval (Dr. Lee & Dr. Pranav) Before Milestone 1 Training (`Stages 9–12`):**
  1. Approve/finalize `115`-chemical regulatory DNT labels (`16` `PROPOSED_AMBIGUOUS`, `5` `PROPOSED_POSITIVE`, `24` `RETAIN_UNLABELED`).
  2. Approve primary statistical method for the `34` DEG-divergent fractional-count comparisons (`limma_voom_mor_v1` recommended vs stored `deseq2_wald`).
  3. Approve `GSE222509` `RUN_20261210_203516_GSE222509_TXIMPORT_09dc293d` as `ACCEPT_WITH_LIMITATIONS`.
  4. Approve Stage 8B cross-condition network eligibility for the `150` comparisons (`GSE63935` + `GSE213302`) strictly within training partitions.
  5. Approve final Milestone 1 training-cohort freeze (`Stages 9–12` remain on hold until sign-off).
