# AOP Integration Architecture, Workflow, and Milestone 1 vs. Milestone 2 Comparison

## 1. Module Architecture (`src/aop/`)
- `src/aop/config.py`: Disabled-by-default governance flags (`ENABLE_AOP_INTEGRATION = False`, `ENABLE_AOP_FEATURES_FOR_TRAINING = False`, `ENABLE_AOP_UI = False`) and Model A–D definitions.
- `src/aop/models.py`: Immutable dataclasses for AOPs, MIEs/KEs/AOs, KERs, gene/GO/KEGG mappings, and Key Event perturbation scores.
- `src/aop/database.py`: Loads, deduplicates, and versions 14 OECD AOP-Wiki DNT AOPs from cached JSONs (`data/cache/aop/raw_aopwiki/`) with SHA-256 provenance.
- `src/aop/mapping.py`: Standardizes gene symbols, GO BP IDs, and KEGG IDs and maps DEG/GSEA outputs to Key Events.
- `src/aop/scoring.py`: Computes evidence-weighted KE scores separating human-verified from non-human evidence and direct from indirect links.
- `src/aop/governance.py`: Enforces `assert_no_aop_leakage()` (blocking DNT labels and chemical-identity/stressor shortcuts), flags cohort-overlapping PMIDs, and restricts feature scaling to `TRAIN` partitions only.
- `src/aop/pipeline.py`: Standalone runner (`allow_standalone=True`) consuming validated Stage 9/7B/8C outputs without modifying Stages 1–8D.
- `src/aop/ui.py` & `app.py`: Disabled-by-default Streamlit explorer gated behind `ENABLE_AOP_UI`.

## 2. Milestone 1 vs. Milestone 2 Model Configurations (No Models Trained Yet)
| Configuration | Milestone | Transcriptomic Signature | AOP Features | Stage 8E Chemical Descriptors | Enabled by Default | Description |
|---|---|---:|---:|---:|---:|---|
| Model A | Milestone 1 (Active Baseline) | True | False | False | True | Transcriptomic genetic signature only (validated Milestone 1 baseline). |
| Model B | Milestone 2 (Disabled Pending Approval) | True | True | False | False | Transcriptomic genetic signature + AOP key-event features. |
| Model C | Milestone 2 (Disabled Pending Approval) | True | False | True | False | Transcriptomic genetic signature + Stage 8E chemical descriptors. |
| Model D | Milestone 2 (Disabled Pending Approval) | True | True | True | False | Transcriptomic genetic signature + AOP features + Stage 8E chemical descriptors. |
