# Stage 8E — Scientific Validation Report (Post-Audit Revision)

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
  - The remaining `4` candidate chemicals (`Kainate`, `Methadone`, `Diphenhydramine` in pending `GSE210682`; `Phenytoin` in `CORRECTION_REQUIRED` `GSE222509`) account for the full `119` (`115 + 4 = 119`).

---

## 2. Reconciled Quantitative Coverage Summary (119 Candidate Chemicals)

| Metric | Count | Reconciled Breakdown |
|---|---:|---|
| Total candidate chemicals | **119** | `100%` of v21 119 candidates |
| Fully resolved identities | **103** | PubChem CID + CAS RN + PubChem-derived CompTox DTXSID + unambiguous small-molecule/polymer/biologic class |
| Partially resolved identities | **13** | `6` lacking `DTXSID` in PubChem RegistryID xrefs (`2BPA`, `Exenatide`, `Glucosamine`, `Maneb`, `Monosodium glutamate`, `Vincristine`) + `7` with GEO tested-form/isomer/salt ambiguity (`BHA`, `Dioxin`, `Arsenic`, `Cadmium`, `Manganese`, `Lead acetate`, `Kainate`) |
| Unresolved identities | **3** | `DG` (ambiguous abbreviation in `GSE213302`), `Ficoll 400` (polymer), `PEG 3350` (polymer) (`103 + 13 + 3 = 119`) |
| Valid RDKit physicochemical descriptors | **105** | `102` `ORGANIC_SMALL_MOLECULE` + `3` `SALT_OR_IONIC_ORGANIC` (`102 + 3 = 105`; `100%` of eligible organic/salt compounds) |
| Valid RDKit Morgan fingerprints | **105** | `radius=2`, `nbits=2048`, `includeChirality=True`, `rdkit=2026.09.3` |
| Chemicals with ChEMBL targets/MOAs | **30** | `38` curated ChEMBL mechanism records with PubMed/ChEMBL references |
| Unsupported for small-molecule QSAR | **14** | `4` `METAL_OR_INORGANIC` + `2` `ORGANOMETALLIC` + `4` `POLYMER_OR_MACROMOLECULE` + `3` `PEPTIDE_OR_BIOLOGIC` + `1` `UNRESOLVED_OR_AMBIGUOUS` (`105 + 14 = 119`) |

---

## 3. Experimental Form, Isomer, Salt, and Database Provenance Audit

1. **GEO Tested-Form Verification (Beyond CAS/PubChem First Match):**
   - **BHA (`Butylated hydroxyanisole (BHA)`):** Flagged `ISOMER_MIXTURE_AMBIGUITY_IN_GEO` and `PARTIALLY_RESOLVED`. GEO reports `Butylated hydroxyanisole` / `BHA` without specifying pure 2-BHA vs 3-BHA; commercial BHA (CAS `25013-16-5`) is a mixture (~90% 3-BHA `2-tert-butyl-4-methoxyphenol`, CAS `121-00-6` + ~10% 2-BHA). Mapped to predominant 3-BHA with explicit caveat.
   - **Dioxin:** Flagged `CLASS_NAME_AMBIGUOUS_IN_GEO` and `PARTIALLY_RESOLVED` (GEO reports generic `Dioxin`; mapped to `2,3,7,8-TCDD` with explicit caveat).
   - **Metals & Metal Salts (`Arsenic`, `Cadmium`, `Manganese`, `Lead acetate`):** Flagged `METAL_SALT_FORM_UNSPECIFIED_IN_GEO` / `METAL_SALT_HYDRATE_UNSPECIFIED_IN_GEO` and `PARTIALLY_RESOLVED`; blocked from organic QSAR descriptors (`descriptors_applicable = False`).
   - **Organic Salts & Counterions (`Monosodium glutamate`, `Naproxen sodium`, `Amprolium`, `Kainate`):** Tested-form counterions (`[Na+]`, `O; [Na+]`, `[Cl-]`) are separated cleanly from standardized parents via RDKit `LargestFragmentChooser` + `Uncharger`. `Kainate` is flagged `SALT_COUNTERION_UNSPECIFIED_IN_GEO`.
   - **Stereoisomers:** RDKit `FindMolChiralCenters(..., includeUnassigned=True)` classifies `43` compounds with `defined_stereochemistry`, `14` with `unspecified_stereocenter_or_racemic` (e.g., `Thalidomide`, `Ibuprofen`, `Fluoxetine`, `Methadone`, `Permethrin`, `2BPA`, `PGBE`), `59` `achiral_no_stereocenters`, and `3` unresolved (`DG`, `Ficoll 400`, `PEG 3350`).
2. **EPA CompTox `DTXSID` Provenance:** All `110` populated `comptox_dtxsid` values are explicitly tagged `dtxsid_source = PUBCHEM_REGISTRYID_XREF` (derived from PubChem `xrefs/RegistryID`), NOT direct EPA CompTox CTX API verification.
3. **CTD Implementation Status:** `CTD` is **NOT_IMPLEMENTED** (`stage8e_data_provenance_manifest.json` records `CTD: NOT_IMPLEMENTED`). No CTD targets or interactions are claimed.
4. **Chemical Grouping, Scaffold Grouping & Leakage Prevention:** `compound_to_experimental_contrast_mapping.csv` provides `compound_group_id_for_splitting` (`118` groups via `parent_inchikey_connectivity`), `scaffold_id_for_splitting` (`64` Murcko scaffolds), and `study_family_id_for_splitting` (`dataset_id`). `assert_no_label_leakage` verified across all generated matrices.
5. **Separation of Feature Availability from Training Eligibility:** `compound_to_experimental_contrast_mapping.csv` separates `chemical_descriptors_available` / `chemical_fingerprints_available` (`221` active contrasts with descriptors; `28` transcriptomics-only fallback) from `transcriptomics_register_accepted` (`249`) and `final_training_eligibility_status` (`PENDING_INDEPENDENT_REVIEW` / `EXCLUDED_OR_HOLD`).
