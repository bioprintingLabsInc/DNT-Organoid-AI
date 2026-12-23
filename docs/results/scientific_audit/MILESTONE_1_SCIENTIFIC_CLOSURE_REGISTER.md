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

---

## 3. Executed Targeted Reprocessing & Exclusion Enforcement (2026-12-18 / 2026-12-19)

- **Targeted 34-Comparison Reprocessing (`Stages 1–8D`, historical runs preserved):**
  - `GSE324518` (`2` active + `1` excluded mixture): `RUN_20261218_191216_GSE324518_3c91f3ad` (`limma_voom_mor_v1`, `moderated_t` on unrounded `read_count_*`; `DE=41,380`, `GO=13,082`, `KEGG=985`, `8D=328,005`).
  - `GSE335920` (`18` active): `RUN_20261218_171406_GSE335920_fdb19ea1` (`limma_voom_mor_v1`, `moderated_t` on unrounded RSEM counts; `DE=327,943`, `58,315` sig DEGs, `GO=80,599`, `KEGG=5,921`, `8D=2,091,602`).
  - `GSE171566` (`14` active + `16` excluded mixtures): `RUN_20261219_043530_GSE171566_1ff32111` (`edger_tmm_qlf` with `signed_sqrt_quasi_likelihood_f` and `original_test_statistic` preserved; `DE=435,928`, `13,904` sig DEGs, `GO=129,966`, `KEGG=9,770`, `8D=3,818,459`).
- **Exploratory & Mixture Exclusion Enforcement:**
  - `GSE166297` (`10` comparisons) reclassified to `EXPLORATORY_ONLY` (`EXPLORATORY_ONLY_TECHNICAL_REPLICATES`) in `FINAL_271_COMPARISON_ACCEPTANCE_REGISTER.csv`.
  - All `19` `EXCLUDE_FROM_SINGLE_CHEMICAL_POOLING`, `10` `EXPLORATORY_ONLY`, and `2` `NEEDS_REVIEW` comparisons enforced as excluded in Stage 8B (`src/features/coresponse/cross_condition.py`), the governed training loader (`load_governed_training_contrasts` in `src/chemical_characterization/governance.py`), and `src/reporting/team_review_export.py`.
- **Final Reconciled Cohort (Pending Research-Team Approval for `Stages 9–12`):**
  - **240** eligible single-chemical comparisons (`46` `ACCEPT` + `194` `ACCEPT_WITH_LIMITATIONS`) across **111** unique chemicals and **25** datasets.
  - **32** excluded/pending comparisons in `DNT_Excluded_and_Pending_Datasets.xlsx` (`19` `EXCLUDE_FROM_SINGLE_CHEMICAL_POOLING`, `10` `EXPLORATORY_ONLY`, `2` `NEEDS_REVIEW`, `1` `GSE210682` `PENDING`).
  - **170** updated readable CSVs published to Google Drive `Scientific_Review` and [DNT_Active_Scientific_Review.xlsx](https://docs.google.com/spreadsheets/d/1LK1YdnZJ8KVRleSxbw2iauutszRvDu29/edit) updated in-place.

---

## 4. `GSE210682` (Methadone) Completion & Independent Validation (2026-12-23)

- **Input & Quantification Provenance:**
  - `14` samples (`GSM6435443`–`GSM6435456`), `63,140` genes (`Ensembl 112`), `STAR + featureCounts (-s 2, REVERSE_STRANDED)` completed in Colab; `GSE210682_counts.tsv` SHA-256 `49e73bb5c67f3ac7efd6225b40f2e79da78c2ecd258994f231a45bbcef21b941`.
- **Downstream Execution (`BULK_RAW_COUNT_PIPELINE`, `R 4.4.3`, `Bioconductor 3.20`, `DESeq2 1.46.0`):**
  - Run ID: `RUN_20261223_184040_GSE210682_673aeb13` (`overall_status: PASSED`, Stage 6A QC `PASS`, Stages 1–8D complete; Stage 8B `SKIPPED` as single-chemical dataset).
  - **`ipsc_line_a` (`3v3`):** `63,140` evaluated genes, **`10,145` significant DEGs (`FDR < 0.05`)** (`4,771` up, `5,374` down; `8,061` at `FDR < 0.01`), `1,050` significant GO BP pathways (`4,963` evaluated), `88` significant KEGG pathways (`344` evaluated), `THBS1` `log2FC = -2.505` (`FDR = 4.71e-10`). Independent standalone `DESeq2` reproduction: `r(log2FC) = 1.000000`, `max |diff| = 1.26e-8`.
  - **`ipsc_line_b` (`4v4`):** `63,140` evaluated genes, **`6,373` significant DEGs (`FDR < 0.05`)** (`2,907` up, `3,466` down; `4,227` at `FDR < 0.01`), `1,503` significant GO BP pathways (`4,973` evaluated), `136` significant KEGG pathways (`347` evaluated), `THBS1` `log2FC = -2.957` (`FDR = 2.86e-6`). Independent standalone `DESeq2` reproduction: `r(log2FC) = 1.000000`, `max |diff| = 5.00e-9`.
- **Updated Cohort Totals (Pending Research-Team Approval for `Stages 9–12`):**
  - **26** active datasets (`242` accepted comparisons: `48` `ACCEPT` + `194` `ACCEPT_WITH_LIMITATIONS`), **112** unique active chemicals (`756` unique active GSMs; `0` GSMs lost across `2,544` master GSMs), and **31** excluded/pending comparisons (`19` mixtures, `10` `GSE166297` `EXPLORATORY_ONLY`, `2` `GSE63935` `NEEDS_REVIEW`).

---

## 5. Task 2 — Statistical Threshold Validation (`FDR < 0.05` vs. `FDR < 0.01`, 2026-12-23)

- **Scope:** All `242` accepted comparisons (`26` datasets, `112` chemicals, `756` unique active GSMs); `31` excluded/pending comparisons excluded.
- **Key Findings ([TASK_2_FDR_SENSITIVITY_REPORT.md](file:///C:/Projects/DNT-Organoid-AI/docs/results/scientific_audit/task2_fdr_sensitivity/TASK_2_FDR_SENSITIVITY_REPORT.md)):**
  - Total DEGs: `300,286` (`FDR < 0.05`) vs `180,818` (`FDR < 0.01`, `60.22%` retained, `100%` strict subset); median DEGs/comparison drops from `140.5` to `17.0`; zero-DEG comparisons double (`7 -> 15`, including `4` DNT-positive comparisons).
  - Recurrent genes across `>= 10` distinct DNT-positive chemicals drop from `1,150` (`0.05`) to `23` (`0.01`); at `>= 15` chemicals, `349 -> 0`.
  - Pathway hits (full ranked GSEA preserved): GO BP `95,402 -> 50,289` (`52.71%`; brain-dev `8,665 -> 4,724`); KEGG `11,583 -> 6,595` (`56.94%`; brain-dev `546 -> 335`).
- **Recommendation:** **Use both thresholds for different purposes** — retain `FDR < 0.05` for primary discovery and ML feature engineering, and apply `FDR < 0.01` as a Tier-1 high-stringency biomarker prioritization filter.

---

## 6. Task 3 — Final DNT Chemical Classification & Independent Evidence Validation (2026-12-23)

- **Scope:** All `112` unique active chemicals (`26` datasets, `242` accepted comparisons, including `Methadone` from `GSE210682`; `4` `GSE166297` `EXPLORATORY_ONLY` chemicals remain excluded).
- **Verification & Key Corrections (`scripts/run_task3_chemical_audit.py`):**
  - Cross-checked against OECD No. 377 (2023), Aschner et al. (2017, `PMC5250586` Tables 4–5), Martin et al. (2022, `10.1016/j.ntt.2022.107117`), FDA/EPA/EFSA/ATSDR/NTP assessments, and `105` NCBI PubMed records (`verified_pubmed_metadata.json`).
  - Verified primary DNT/teratology citations for `Propylthiouracil` (`PMID:18573268`), `Diazinon` (`PMID:18335101` / `PMC2265026`), `Isotretinoin` (`PMID:3162101`), `Cyclopamine` (`PMID:9716521`), `GDC-0449`/Vismodegib (`PMID:24692404` & FDA Erivedge Boxed Warning), `LDE225`/Sonidegib (FDA Odomzo Boxed Warning), `Dioxin`/TCDD (`PMID:18227101`), `2-Imidazolidinethione`/ETU (`PMID:3603406`, `PMID:2189164`), `Bisindolylmaleimide I` (`PMID:27903287`), and `Methadone` (OECD 377 `POSITIVE` + `PMID:31930416`).
  - Removed erroneous `PMID:35293284` from `β-Estradiol` and non-DNT `PMID:28302010` from `GDC-0449`; reclassified `8` author-only or unverified-analogy chemicals (`Amprolium`, `4-hydroxy-tamoxifen`, `Arabinose`, `Carbenicillin`, `Ficoll 400`, `Maltose`, `PEG 3350`, `PVP`) to `UNLABELED`.
- **Updated Task 3 Totals (Pending Independent Team Approval):**
  - **Positive:** `43` chemicals (`96` comparisons)
  - **Negative:** `17` chemicals (`54` comparisons)
  - **Ambiguous:** `20` chemicals (`29` comparisons)
  - **Unlabeled:** `32` chemicals (`63` comparisons)
  - **Binary-Labeled Cohort (Positive + Negative):** `60` chemicals covering `150` comparisons (`PENDING` Dr. Lee & Dr. Pranav approval).
- **Deliverables:** `outputs/Task_3_112_Chemical_DNT_Evidence_Audit.xlsx`, `outputs/Task_3_Dr_Lee_Chemical_Classification_Lists.docx`, and `docs/results/scientific_audit/task3_chemical_classification/` (archived in Google Drive `Scientific_Review/Task_3_Chemical_Classification_Validation`).
