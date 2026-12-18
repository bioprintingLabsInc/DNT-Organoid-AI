# Stage 8E — Chemical Identity and Molecular Characterization Implementation Documentation

## Overview

`src/chemical_characterization/` implements Stage 8E as an independent, modular feature-generation stage alongside Stages 8A–8D. It standardizes chemical identities, computes RDKit physicochemical descriptors and Morgan fingerprints, retrieves curated target/mechanism annotations, and maps chemical features to experimental contrasts without altering existing DNT labels or blocking transcriptomics-only workflows.

## Module Structure

- `src/chemical_characterization/models.py`: Data structures (`ChemicalCategory`, `ResolutionStatus`, `ChemicalIdentityRecord`, `PhysicochemicalDescriptorRecord`, `MolecularFingerprintRecord`, `TargetMechanismRecord`, `Stage8EResult`).
- `src/chemical_characterization/governance.py`: Non-leakage guards (`assert_no_label_leakage`), mandatory quarantine production loader (`load_governed_chemical_features`, no bypass option), separate audit-only diagnostic loader (`load_diagnostic_chemical_features_unfiltered`), CAS check-digit validation (`validate_cas_check_digit`), applicability gates (`can_compute_organic_descriptors`), canonical compound key normalization (`canonicalize_compound_key`), and verified-form concentration conversion (`convert_concentration_to_um`).
- `src/chemical_characterization/descriptors.py`: RDKit (`2026.09.3`) structure standardization (`standardize_smiles_with_rdkit`), 10 physicochemical descriptors (`compute_descriptors_for_identity`), Morgan fingerprints (`radius=2`, `nbits=2048`, `includeChirality=True`), and Tanimoto similarity (`tanimoto_similarity`).
- `src/chemical_characterization/resolvers.py`: Disk-cached HTTP client (`CachedChemicalClient` storing provenance-stamped JSON responses under `data/cache/stage8e/`) querying PubChem PUG-REST, EPA CompTox `DTXSID` cross-references, and ChEMBL REST API, with explicit category overrides for metals, organometallics, polymers, biologics, and ambiguous names.
- `src/chemical_characterization/pipeline.py`: End-to-end Stage 8E runner (`run_stage8e`) supporting both the 119 v21 candidate chemicals and arbitrary unseen chemical lists (`--offline-only` reproducible mode supported).

## Reproducible Execution

```bash
# Run with live API + disk cache
python -m src.chemical_characterization.pipeline

# Run strictly from cached responses (offline reproducible)
python -m src.chemical_characterization.pipeline --offline-only

# Run Stage 8E validation tests
python -m pytest tests/chemical_characterization/test_stage8e_chemical_characterization.py -v
```

## Future Model Compatibility

`compound_to_experimental_contrast_mapping.csv` provides:
- `compound_group_id_for_splitting`: `parent_inchikey_connectivity` (14-char InChIKey connectivity block) or `canonical_compound_id` for compound-safe splitting.
- `scaffold_id_for_splitting`: RDKit Murcko scaffold SMILES for structure-aware splitting.
- `study_family_id_for_splitting`: `dataset_id` for study-safe splitting.
- `transcriptomics_only_eligible` and `chemical_descriptors_available`: enables (1) Transcriptomics-only, (2) QSAR-only, and (3) Hybrid multimodal model configurations without excluding transcriptomic datasets lacking small-molecule descriptors.
