# DNT-Organoid-AI — Master Scientific Results Index

This index provides the permanent, cryptographically verified record of validated production runs executed under the **DNT-Organoid-AI** framework. Full results, including contrast-specific DESeq2 differential expression tables, GSEA GO/KEGG pathway enrichments, QC reports, and evidence registries, are permanently preserved as GitHub Release attachments and verified with bit-level SHA-256 checksums.

---

## 1. Verified Production Runs Summary

| Dataset Accession | Production Run ID | Execution Date (UTC) | Git Commit SHA | Sample Count | Contrasts | Artifact Count | Statistical Design | Pipeline Status | Archive Package (GitHub Release) |
| :--- | :--- | :--- | :--- | :---: | :---: | :---: | :---: | :---: | :--- |
| **GSE232218** | `RUN_20261129_182654_GSE232218_3bf07923` | 2026-11-29 | `2069211` | 15 | 3 | 18 | `~ condition` | **PASSED** | [Download Archive](https://github.com/bioprintingLabsInc/DNT-Organoid-AI/releases/download/v2026.11-pilot-results/RUN_20261129_182654_GSE232218_3bf07923.tar.gz) |
| **GSE166297** | `RUN_20261130_003542_GSE166297_dc34efac` | 2026-11-30 | `3c31418` | 88 | 10 | 39 | `~ batch + condition` | **PASSED** | [Download Archive](https://github.com/bioprintingLabsInc/DNT-Organoid-AI/releases/download/v2026.11-pilot-results/RUN_20261130_003542_GSE166297_dc34efac.tar.gz) |

**GitHub Release Tag:** [`v2026.11-pilot-results`](https://github.com/bioprintingLabsInc/DNT-Organoid-AI/releases/tag/v2026.11-pilot-results)  
**Release Name:** `DNT-Organoid-AI Pilot Production Results (GSE232218 & GSE166297)`  
**Repository:** `bioprintingLabsInc/DNT-Organoid-AI`

---

## 2. Dataset Records

### GSE232218 — Human Cerebral Organoid Model

- **Dataset Accession:** `GSE232218`
- **Biological System:** Human cerebral organoids (differentiated neural models)
- **Production Run ID:** `RUN_20261129_182654_GSE232218_3bf07923`
- **Execution Window:** `2026-11-29T18:26:54.298272+00:00` to `2026-11-29T18:51:48.676978+00:00`
- **Pipeline Execution Route:** `BULK_RAW_COUNT_PIPELINE`
- **Execution Git SHA:** `20692119cb2e517428db39b85c708e573b8e57d4` (`2069211`)
- **Overall Status:** `PASSED`
- **Sample Count:** 15 GSM samples across 4 conditions (Vehicle Control + 3 treatments; triplicates)
- **Statistical Model Design:** `~ condition` (single donor/cell line, unbatched triplicates: 3 treated vs. 3 controls per contrast)

#### Treatment vs. Control Comparisons (3 Contrasts across 2 Chemicals)
1. `contrast_GSE232218_exp_GSE232218_01_cond_exp_GSE232218_01_chir99021_10_0uM_vs_cond_exp_GSE232218_01_control`:
   - **Compound:** CHIR99021
   - **Dose:** 10.0 µM
   - **Treatment Condition ID:** `cond_exp_GSE232218_01_chir99021_10.0uM`
   - **Matched Control ID:** `cond_exp_GSE232218_01_control`
2. `contrast_GSE232218_exp_GSE232218_01_cond_exp_GSE232218_01_valproic_acid_200_0uM_vs_cond_exp_GSE232218_01_control`:
   - **Compound:** Valproic Acid
   - **Dose:** 200.0 µM
   - **Treatment Condition ID:** `cond_exp_GSE232218_01_valproic_acid_200.0uM`
   - **Matched Control ID:** `cond_exp_GSE232218_01_control`
3. `contrast_GSE232218_exp_GSE232218_01_cond_exp_GSE232218_01_valproic_acid_400_0uM_vs_cond_exp_GSE232218_01_control`:
   - **Compound:** Valproic Acid
   - **Dose:** 400.0 µM
   - **Treatment Condition ID:** `cond_exp_GSE232218_01_valproic_acid_400.0uM`
   - **Matched Control ID:** `cond_exp_GSE232218_01_control`

#### Cryptographic Input Integrity
- **Raw Input File:** `data/raw/GSE232218/GSE232218_gene_expected_count.txt.gz`
- **Input File Size:** 1,960,948 bytes
- **Input SHA-256:** `8a1c28c9f43e99bf706325a65a9b19ec236fff24fa15c4b5127259dd6877e0cf`

#### Remote Backup & Artifact Details
- **Archive Filename:** `RUN_20261129_182654_GSE232218_3bf07923.tar.gz`
- **Archive Size:** 73,181,203 bytes (73.2 MB)
- **Archive SHA-256:** `412f221046eaa5303013fb5ed2ae608bf4a07b82bb1a1e43081b071707bcbd40`
- **Total Run Artifacts:** 18 files (including contrast-specific GSEA GO BP, GSEA KEGG, and Stage 8D Evidence files)
- **Embedded Checksum Manifest:** `checksums.sha256` and `artifact_catalog.json`

---

### GSE166297 — Multidose Chemical Screening in 3D Neural Organoid Model

- **Dataset Accession:** `GSE166297`
- **Biological System:** Human 3D neurospheres / neural organoids (H9 human embryonic stem cell line-derived)
- **Production Run ID:** `RUN_20261130_003542_GSE166297_dc34efac`
- **Execution Window:** `2026-11-30T00:35:42.105436+00:00` to `2026-11-30T01:52:48.634108+00:00`
- **Pipeline Execution Route:** `BULK_RAW_COUNT_PIPELINE`
- **Execution Git SHA:** `3c314182812d14b9f11cf21bf1bce0c9cd923764` (`3c31418`)
- **Overall Status:** `PASSED`
- **Sample Count:** 88 GSM samples (8 biological replicates per condition across 11 conditions: 1 shared vehicle control + 10 treatments across 5 chemicals)
- **Statistical Model Design:** `~ batch + condition` (evaluates treatment vs. control adjusted for experimental batches `run_1` through `run_6`, full-rank model matrix with 16 samples per contrast: 8 treated and 8 matched controls)

#### Treatment vs. Control Comparisons (10 Contrasts across 5 Chemicals)
1. `contrast_GSE166297_exp_GSE166297_01_cond_exp_GSE166297_01_acrylamide_6_5uM_vs_cond_exp_GSE166297_01_control`:
   - **Compound:** Acrylamide (ACR)
   - **Concentration:** 6.5 µM (benchmark: IC20/100)
   - **Treatment Condition ID:** `cond_exp_GSE166297_01_acrylamide_6.5uM`
   - **Matched Control ID:** `cond_exp_GSE166297_01_control`
   - **Evidence File:** `chemical_gene_pathway_evidence_contrast_GSE166297_exp_GSE16629_cf366d1d.csv`
2. `contrast_GSE166297_exp_GSE166297_01_cond_exp_GSE166297_01_acrylamide_450_0uM_vs_cond_exp_GSE166297_01_control`:
   - **Compound:** Acrylamide (ACR)
   - **Concentration:** 450.0 µM (benchmark: IC5)
   - **Treatment Condition ID:** `cond_exp_GSE166297_01_acrylamide_450.0uM`
   - **Matched Control ID:** `cond_exp_GSE166297_01_control`
   - **Evidence File:** `chemical_gene_pathway_evidence_contrast_GSE166297_exp_GSE16629_17fe9117.csv`
3. `contrast_GSE166297_exp_GSE166297_01_cond_exp_GSE166297_01_chlorpyrifos_0_3uM_vs_cond_exp_GSE166297_01_control`:
   - **Compound:** Chlorpyrifos (CPF)
   - **Concentration:** 0.3 µM (benchmark: IC20/100)
   - **Treatment Condition ID:** `cond_exp_GSE166297_01_chlorpyrifos_0.3uM`
   - **Matched Control ID:** `cond_exp_GSE166297_01_control`
   - **Evidence File:** `chemical_gene_pathway_evidence_contrast_GSE166297_exp_GSE16629_371d0c28.csv`
4. `contrast_GSE166297_exp_GSE166297_01_cond_exp_GSE166297_01_chlorpyrifos_15_0uM_vs_cond_exp_GSE166297_01_control`:
   - **Compound:** Chlorpyrifos (CPF)
   - **Concentration:** 15.0 µM (benchmark: IC5)
   - **Treatment Condition ID:** `cond_exp_GSE166297_01_chlorpyrifos_15.0uM`
   - **Matched Control ID:** `cond_exp_GSE166297_01_control`
   - **Evidence File:** `chemical_gene_pathway_evidence_contrast_GSE166297_exp_GSE16629_94afaa00.csv`
5. `contrast_GSE166297_exp_GSE166297_01_cond_exp_GSE166297_01_fluoxetine_0_12uM_vs_cond_exp_GSE166297_01_control`:
   - **Compound:** Fluoxetine (FLX)
   - **Concentration:** 0.12 µM (benchmark: IC20/100)
   - **Treatment Condition ID:** `cond_exp_GSE166297_01_fluoxetine_0.12uM`
   - **Matched Control ID:** `cond_exp_GSE166297_01_control`
   - **Evidence File:** `chemical_gene_pathway_evidence_contrast_GSE166297_exp_GSE16629_567fadf4.csv`
6. `contrast_GSE166297_exp_GSE166297_01_cond_exp_GSE166297_01_fluoxetine_10_0uM_vs_cond_exp_GSE166297_01_control`:
   - **Compound:** Fluoxetine (FLX)
   - **Concentration:** 10.0 µM (benchmark: IC5)
   - **Treatment Condition ID:** `cond_exp_GSE166297_01_fluoxetine_10.0uM`
   - **Matched Control ID:** `cond_exp_GSE166297_01_control`
   - **Evidence File:** `chemical_gene_pathway_evidence_contrast_GSE166297_exp_GSE16629_2801bca5.csv`
7. `contrast_GSE166297_exp_GSE166297_01_cond_exp_GSE166297_01_methylmercury_0_0015uM_vs_cond_exp_GSE166297_01_control`:
   - **Compound:** Methylmercury (MeHg)
   - **Concentration:** 0.0015 µM (benchmark: IC20/100)
   - **Treatment Condition ID:** `cond_exp_GSE166297_01_methylmercury_0.0015uM`
   - **Matched Control ID:** `cond_exp_GSE166297_01_control`
   - **Evidence File:** `chemical_gene_pathway_evidence_contrast_GSE166297_exp_GSE16629_649dc7dc.csv`
8. `contrast_GSE166297_exp_GSE166297_01_cond_exp_GSE166297_01_methylmercury_0_1uM_vs_cond_exp_GSE166297_01_control`:
   - **Compound:** Methylmercury (MeHg)
   - **Concentration:** 0.1 µM (benchmark: IC5)
   - **Treatment Condition ID:** `cond_exp_GSE166297_01_methylmercury_0.1uM`
   - **Matched Control ID:** `cond_exp_GSE166297_01_control`
   - **Evidence File:** `chemical_gene_pathway_evidence_contrast_GSE166297_exp_GSE16629_9c89dbed.csv`
9. `contrast_GSE166297_exp_GSE166297_01_cond_exp_GSE166297_01_valproic_acid_6_0uM_vs_cond_exp_GSE166297_01_control`:
   - **Compound:** Valproic Acid (VPA)
   - **Concentration:** 6.0 µM (benchmark: IC20/100)
   - **Treatment Condition ID:** `cond_exp_GSE166297_01_valproic_acid_6.0uM`
   - **Matched Control ID:** `cond_exp_GSE166297_01_control`
   - **Evidence File:** `chemical_gene_pathway_evidence_contrast_GSE166297_exp_GSE16629_13ce5887.csv`
10. `contrast_GSE166297_exp_GSE166297_01_cond_exp_GSE166297_01_valproic_acid_250_0uM_vs_cond_exp_GSE166297_01_control`:
   - **Compound:** Valproic Acid (VPA)
   - **Concentration:** 250.0 µM (benchmark: IC5)
   - **Treatment Condition ID:** `cond_exp_GSE166297_01_valproic_acid_250.0uM`
   - **Matched Control ID:** `cond_exp_GSE166297_01_control`
   - **Evidence File:** `chemical_gene_pathway_evidence_contrast_GSE166297_exp_GSE16629_7a2efaba.csv`

#### Cryptographic Input Integrity
- **Raw Input File:** `data/raw/GSE166297/GSE166297_counttable_justified.txt.gz`
- **Input File Size:** 3,580,459 bytes
- **Input SHA-256:** `95d89297602fb8107703e5c0e68a50cfc0604eef3abc60b4d4be26945843d8bd`

#### Remote Backup & Artifact Details
- **Archive Filename:** `RUN_20261130_003542_GSE166297_dc34efac.tar.gz`
- **Archive Size:** 245,205,047 bytes (245.2 MB)
- **Archive SHA-256:** `5ee016386d9671d15fb6c9712a40faa9caf130da89aace48409b9f42643549c9`
- **Total Run Artifacts:** 39 files (including 10 contrast-specific GSEA GO BP files, 10 contrast-specific GSEA KEGG files, and 10 Stage 8D Evidence registries)
- **Embedded Checksum Manifest:** `checksums.sha256` and `artifact_catalog.json`

---

## 3. Cryptographic Verification Protocol

To unpack and independently verify any backed-up run on another environment:

```bash
# 1. Download archive from GitHub Release
python scripts/storage/github_release_backup.py download \
    --asset-id <asset_id> \
    --out outputs/archives/<archive_filename>

# 2. Unpack and cryptographically verify all artifacts
python scripts/storage/verify_run_artifacts.py unpack \
    outputs/archives/<archive_filename> \
    outputs/runs/
```

If all extracted artifacts match their cryptographic signatures, the tool outputs:
`UNPACK & VERIFY SUCCESS: All unpacked files match cryptographic SHA-256 signatures.`
If any bit has been modified, corrupted, or deleted, a non-zero exit code is raised with the exact failing files.
