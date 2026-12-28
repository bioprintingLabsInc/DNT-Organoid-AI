# AOP Mapping Coverage and Unresolved Evidence Report (Task 5)

**Database Version:** `AOP-Wiki-API-2026-12-28`  
**Retrieval Date (UTC):** `2026-12-28T18:03:18Z`  
**Activation Status:** `ENABLE_AOP_INTEGRATION=False`, `ENABLE_AOP_FEATURES_FOR_TRAINING=False`, `ENABLE_AOP_UI=False`

---

## 1. Curated AOP Database Summary
- **Total Curated DNT/Neurotoxicity AOPs:** 14
- **OECD WPHA/WNT Endorsed AOPs:** 8 (`AOP:3, 12, 13, 17, 42, 48, 54, 442`)
- **Under Development / Proposed AOPs:** 6 (`AOP:134, 152, 260, 281, 300, 405`)
- **Duplicate Key Events Collapsed:** 0
- **Prioritized Human Neurodevelopmental Processes Covered:** 12 / 12

## 2. AOP–Gene–Pathway Mapping Coverage (131 Key-Event Mappings)
- **Direct Evidence (`DIRECT_EVIDENCE`):** 97
- **Indirect Association (`INDIRECT_ASSOCIATION`):** 34
- **Unsupported (`UNSUPPORTED`):** 0
- **Human-Relevance Verified:** 127
- **Non-Human Mammalian Only (Quarantined from Human-Only Score):** 4
- **Mappings with Documented Uncertainty / Conflicting Context:** 74

## 3. Transcriptomic Cohort Coverage, 242 vs. 254 Reconciliation & Unresolved Items
- **Stage 9 Consolidated Accepted Contrasts Inspected:** 242 (26 accepted datasets, 112 active chemicals)
- **Additional Candidate Contrasts (254 − 242 = 12, `CANDIDATE_PENDING_APPROVAL`):**
  - **`GSE164788` (8 comparisons):** Metformin (`0.3, 1.0, 3.0, 10.0 µM`), Resveratrol (`1.0, 10.0 µM`), and Rotenone (`1.0, 10.0 µM`) in human ReNcell VM neural/glial cells (`CANDIDATE_PENDING_APPROVAL` — excluded from active Stage 9/10 modeling until team approval).
  - **`GSE247159` (4 comparisons):** Metformin (`1000.0 µM`) across adult/pediatric `A2B5+` / `A2B5-` primary human brain oligodendrocyte-lineage cells (`CANDIDATE_PENDING_APPROVAL` — excluded from active Stage 9/10 modeling until team approval).
- **Contrasts with Local Stage 7B/8C CSVs on Workstation:** 242
- **Contrasts Archived in Google Drive (Not Local):** 0
- **Generated Key-Event Perturbation Scores:** 31702

### Unresolved / Scientific Limitations
1. **Transcriptomic Perturbation != Experimental AOP Proof:** Gene and pathway shifts indicate *putative* perturbation only; electrophysiological MEA, thyroid hormone, or histological endpoints are not directly measured by bulk RNA-seq.
2. **Remote Google Drive Storage:** 0 contrasts have their full Stage 7B/8C CSVs stored in Google Drive rather than local disk; full-cohort Milestone 2 scoring will fetch those validated CSVs on demand after Milestone 2 approval.
3. **Organoid Biological Constraints:** Early-stage brain organoids (<Day 60) have limited mature oligodendrocyte myelination and may lack resident microglia unless co-cultured.
