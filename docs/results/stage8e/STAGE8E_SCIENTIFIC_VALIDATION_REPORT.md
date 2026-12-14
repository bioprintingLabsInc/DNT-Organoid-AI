# Stage 8E — Scientific Validation Report

**Date (UTC):** 2026-12-14  
**Branch:** `feat/stage8e-chemical-characterization`  
**RDKit Version:** `2026.09.3`  
**Scope:** `119` unique candidate chemicals from `data/manifests/v21_filtered_execution_manifest.json` (`263` replicated comparisons) reconciled against `docs/results/scientific_audit/FINAL_271_COMPARISON_ACCEPTANCE_REGISTER.csv` (`271` evaluated comparisons; `249` active accepted comparisons).

---

## 1. Pre-Implementation Reconciliation

- `v21_filtered_execution_manifest.json`: `119` unique candidate chemicals across `263` inferential-eligible comparisons (`28` datasets).
- `DNT_Master_Consolidated_Review_Workbook.xlsx` (`Chemical & DNT Labels`): `119` chemicals flagged `in_v21_119_candidates == True` (`100%` set match with `v21_filtered_execution_manifest.json`).
- `FINAL_271_COMPARISON_ACCEPTANCE_REGISTER.csv`: `271` total evaluated comparisons (`249` `ACCEPT` / `ACCEPT_WITH_LIMITATIONS`, `19` `EXCLUDE_FROM_SINGLE_CHEMICAL_POOLING`, `2` `NEEDS_REVIEW`, `1` `CORRECTION_REQUIRED`).
  - `115` distinct compound names appear in the `249` active comparisons (`113` exact + `2` case-variant matches: `Valproic Acid` <-> `Valproic acid` and `L-ascorbic acid (Vitamin C)` <-> `L-ascorbic acid (vitamin C)`).
  - The remaining `4` candidate chemicals (`Kainate`, `Methadone`, `Diphenhydramine` in pending `GSE210682`; `Phenytoin` in `CORRECTION_REQUIRED` `GSE222509`) account for the full `119`.

---

## 2. Quantitative Validation Summary (119 Candidate Chemicals)

| Metric | Count | Notes |
|---|---:|---|
| Total candidate chemicals | **119** | 100% coverage of v21 119 candidates |
| Fully resolved identities | **110** | PubChem CID + CAS RN + CompTox DTXSID + structure/category |
| Partially resolved identities | **6** | `2-Butoxypropanoic acid (2BPA)`, `Exenatide`, `Glucosamine`, `Maneb`, `Monosodium glutamate`, `Vincristine` (PubChem CID + CAS + SMILES present; DTXSID absent in PubChem RegistryID xrefs) |
| Unresolved identities | **3** | `DG` (ambiguous abbreviation in GSE213302), `Ficoll 400` (polymer), `PEG 3350` (polymer) |
| Valid RDKit physicochemical descriptors | **105** | `102` `ORGANIC_SMALL_MOLECULE` + `3` `SALT_OR_IONIC_ORGANIC` (`100%` of eligible organic/salt compounds) |
| Valid RDKit Morgan fingerprints | **105** | `radius=2`, `nbits=2048`, `includeChirality=True`, `rdkit=2026.09.3` |
| Chemicals with ChEMBL targets/MOAs | **30** | `38` curated ChEMBL mechanism records with PubMed/ChEMBL references |
| Unsupported for small-molecule QSAR | **14** | `4` metals/inorganics, `2` organometallics, `4` polymers, `3` peptides/biologics, `1` ambiguous (`DG`) |

---

## 3. Governance & Scientific Validation Checks

1. **Identity & Cross-Database Consistency:** Verified PubChem CID, CAS Registry Number (check-digit validated), EPA CompTox DTXSID (via PubChem RegistryID cross-references), ChEMBL ID (matched by exact InChIKey first, then exact name), Canonical/Isomeric SMILES, InChI, and InChIKey.
2. **Computational vs. Experimental Property Separation:** All 10 RDKit descriptors (`molecular_weight`, `logp`, `tpsa`, `hbd`, `hba`, `rotatable_bonds`, `formal_charge`, `heavy_atom_count`, `ring_count`, `fraction_csp3`) are explicitly tagged `property_source = COMPUTATIONAL_RDKIT` separately from PubChem reference fields (`pubchem_xlogp`, `pubchem_mw`).
3. **Salt & Stereoisomer Handling:** Tested salt/ionic forms (`Monosodium glutamate`, `Naproxen sodium`, `Kainate`) preserve tested-form identifiers separately from RDKit `LargestFragmentChooser` + `Uncharger` parent structures.
4. **Metals, Organometallics, Polymers, Biologics, and Ambiguous Chemicals:** Explicitly blocked from organic QSAR descriptor/fingerprint calculation (`Arsenic`, `Cadmium`, `Manganese`, `Lead acetate`, `Methylmercury`, `Maneb`, `PEG 3350`, `PVP (polyvinylpyrrolidone)`, `Ficoll 400`, `Glycogen`, `Exenatide`, `Liraglutide`, `Semaglutide`, `DG`). No identifiers or structures were fabricated.
5. **DNT Label Leakage Prevention:** `assert_no_label_leakage` verified across `chemical_identity_registry.csv`, `molecular_descriptor_matrix.csv`, `molecular_fingerprint_matrix.csv`, `chemical_target_mechanism_registry.csv`, and `compound_to_experimental_contrast_mapping.csv`.
6. **Transcriptomics-Only Fallback & Splitting Support:** `221` of `249` active accepted comparisons have full chemical descriptors/fingerprints; `28` active comparisons (metals, polymers, biologics, `DG`) retain `transcriptomics_only_eligible = True` with `chemical_descriptors_available = False`. Compound-safe (`compound_group_id_for_splitting`), structure-aware (`scaffold_id_for_splitting`), and study-safe (`study_family_id_for_splitting`) keys are provided for future leak-free CV.

---

## 4. Scientific Limitations & Future Training Eligibility

- **No Premature Predictive Claims:** Stage 8E establishes the chemical feature layer only; no AI/ML model training or comparative QSAR/hybrid benchmarking has been initiated.
- **Unresolved/Non-Small-Molecule Coverage:** `14` candidate chemicals (`28` active comparisons) cannot be represented by standard organic small-molecule descriptors/fingerprints and must either use transcriptomics-only models or specialized inorganic/biologic representations.
- **Target/MOA Coverage:** ChEMBL curated mechanism records cover `30` of `119` chemicals (`38` records); remaining chemicals lack direct ChEMBL mechanism annotations and must not have targets inferred from differential gene expression.
- **Pending Owner/Team Review:** Stage 8E remains on `feat/stage8e-chemical-characterization` pending independent review and owner approval prior to merging or model training.
