# Stage 9–12 Implementation Audit Against `docs/project/PIPELINE_MAP.md`

**Audit Date:** 2026-12-24  
**Scope:** Stages 9–12 architecture, data-leakage safeguards, and pre-training consolidation across **26 accepted datasets, 242 accepted comparisons, and 112 unique active chemicals**.  
**Status:** Read-only audit & Stage 9 consolidation complete. **Model training, signature finalization, and chemical label finalization remain ON HOLD** pending Dr. Lee and Dr. Pranav's approval.

---

## 1. Executive Summary by Stage

| Pipeline Stage (`PIPELINE_MAP.md`) | Current Implementation Status | What Exists | What Requires Modification / Implementation |
|---|---|---|---|
| **Stage 9: Independent DNT Label Curation & Feature Consolidation** | **PARTIAL (Artifact-level + Governance Guards)** | `src/registry/build_chemical_reference_registry.py`; Task 3/3B audited 112-chemical register (`1_corrected_112_chemical_classification_register.csv`); Stage 9 242-comparison consolidation index (`consolidated_242_comparisons_gene_pathway_index.csv`); `load_governed_training_contrasts()` in `src/chemical_characterization/governance.py` | Implement `src/labels/` module to load only team-approved (`pending_team_approval=False`) chemical labels and enforce binary-cohort filtering. |
| **Stage 10: Compound / Study-Safe Dataset Splitting** | **PARTIAL (Stage 8B Partition Guards Only)** | `src/features/coresponse/partitioning.py` (`filter_registry_by_training_partition`, `verify_partition_isolation`, mixture token splitting, `GSE232218` legacy quarantine) | Implement dedicated `src/models/splitting.py` (or `src/validation/splitting.py`) to assign disjoint **Train / Calibration / Untouched Test** splits grouped by canonical chemical identity (`canon_key` / `InChIKey` connectivity) **and** study-family / shared-control groups. |
| **Stage 11: DNT Signature Discovery (Training Only)** | **NOT IMPLEMENTED** | `src/models/` is currently a `.gitkeep` placeholder | Implement `src/models/signature_discovery.py` enforcing training-only feature selection repeated strictly inside each cross-validation training fold, with `assert_no_label_leakage()` checks. |
| **Stage 12: Model Training, Calibration & Untouched Test Evaluation** | **NOT IMPLEMENTED** | `src/models/` and `src/validation/` are currently `.gitkeep` placeholders | Implement `src/models/training.py` and `src/validation/calibration.py` enforcing training-only model fitting, calibration-only probability calibration, and single-pass untouched test evaluation. |

---

## 2. Detailed Verification Against `PIPELINE_MAP.md` Governance Rules

1. **Stage 9 Consolidation (`26` datasets, `242` comparisons, `112` chemicals):**
   - `scripts/consolidate_stage9_gene_pathway_index.py` consolidates Stage 7B differential expression and Stage 8C GO BP / KEGG GSEA counts for all `242` accepted comparisons (`ACCEPT` + `ACCEPT_WITH_LIMITATIONS`), excluding all `31` non-eligible/pending comparisons (`19` mixtures, `10` `GSE166297` `EXPLORATORY_ONLY`, `2` `GSE63935` `NEEDS_REVIEW`).
   - `training_ready` is explicitly `false` while `label_approval_status == "PENDING_TEAM_APPROVAL"`.
2. **Stage 10 Chemical & Study-Family Separation:**
   - Verified in `src/features/coresponse/partitioning.py`: `_split_chemical_tokens()` splits mixture strings (`+`, `|`, `;`), `filter_registry_by_training_partition()` excludes any record matching held-out chemicals or held-out study families, and `verify_partition_isolation()` audits prediction networks against held-out chemicals, study families, and quarantined `GSE232218`.
   - **Modification Needed:** Generalize this into a pre-modeling Stage 10 splitter that partitions the approved binary-labeled comparisons into `TRAIN`, `CALIBRATION`, and `TEST` with zero chemical or study-family overlap.
3. **Stage 11 Training-Only & CV-Fold Signature Discovery:**
   - **Pending Implementation:** Must ensure zero influence from calibration or test partitions on DEG/pathway filtering, stability selection, or feature weighting, and must re-run feature selection inside every CV fold.
4. **Stage 12 Model Training, Calibration & Untouched Test Evaluation:**
   - **Pending Implementation:** Must fit base estimators on `TRAIN`, fit probability calibrators (e.g., Platt/isotonic) on `CALIBRATION` only, and evaluate once on untouched `TEST`.
5. **Milestone 2 Deferral:**
   - Stage 8E chemical descriptors/fingerprints and AOP integration remain deferred to Milestone 2 and are not included in Milestone 1 training inputs.

---

## 3. Automated Regression Enforcement

Added [test_stage9_to_12_governance.py](file:///C:/Projects/DNT-Organoid-AI/tests/validation/test_stage9_to_12_governance.py) verifying:
- Exact 26-dataset / 242-comparison / 112-chemical Stage 9 consolidation and exclusion of the 31 excluded/pending comparisons.
- Training-readiness block while chemical labels remain `PENDING_TEAM_APPROVAL`.
- Stage 10 chemical, mixture, and study-family partition isolation.
- Rejection of `FORBIDDEN_LEAKAGE_COLUMNS` in feature matrices.
- Enforcement that `src/labels/`, `src/models/`, and `src/validation/` remain free of unapproved training/signature-selection code.
