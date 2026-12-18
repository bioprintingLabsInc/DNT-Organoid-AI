# Stage 8B Integration and Scientific Validation Report

**Run ID:** `RUN_STAGE8B_CROSS_CONDITION_20261218_004315`  
**Scope:** Independent integration of within-study co-expression (`within_study.py`), cross-condition co-response (`cross_condition.py`), and biological reference networks (`reference_network.py` / `runner.py`) without repeating validated RNA-seq, DE, GO, KEGG, or Stage 8D analyses.

## 1. Architecture & Preflight Corrections
- **Orchestrator ([orchestrator.py](file:///C:/Projects/DNT-Organoid-AI/src/pipeline/orchestrator.py#L1848-L2045)):** Decoupled within-study co-expression (`analyze_within_study_coexpression`) from cross-condition co-response (`analyze_cross_condition_coresponse`), exporting `stage8b_cross_condition_edges.csv` and `stage8b_cross_condition_topology.csv` when eligible and enforcing training-partition isolation (`verify_partition_isolation`) whenever `training_chemical_ids` or `held_out_chemical_ids` are supplied.
- **Preflight ([preflight.py](file:///C:/Projects/DNT-Organoid-AI/src/pipeline/preflight.py#L521-L560)):** Evaluates homogeneous-arm `N_bio >= 10` (within-study) and `>= 8` contrasts / `>= 4` chemicals (cross-condition) independently, blocking Stage 8B only when both are ineligible.

## 2. Empirical Validation Results (`GSE63935`, `GSE213302`, `GSE166297`)

| Dataset | Accepted Contrasts | Excluded Contrasts | Unique Chemicals | Contrast-Level Edges (`|r|>=0.7`, `FDR<0.05`) | Max FDR | Topology Nodes | Chemical-Collapsed Eligible (`>=8` chems) | Chemical-Collapsed Edges | Final Stage 8B Disposition |
|---|---:|---:|---:|---:|---:|---:|---|---:|---|
| **GSE63935** | 130 | 2 (`NEEDS_REVIEW`) | 66 | 39,433 | 0.000000 | 1,125 | **YES** (66 >= 8) | 5,811 | **PASSED (`ELIGIBLE_CROSS_CONDITION_TRAINING_ONLY`)** |
| **GSE213302** | 20 | 0 | 20 | 9,924 | 0.000579 | 1,666 | **YES** (20 >= 8) | 9,924 | **PASSED (`ELIGIBLE_CROSS_CONDITION_TRAINING_ONLY`)** |
| **GSE166297** | 10 | 0 | 5 | 59,671 (exploratory) | 0.021666 | 2,000 | **NO** (5 < 8) | — | **BLOCKED (`BLOCKED_REPEATED_CHEMICAL_DEPENDENCE`)** |

- **Shared-Control & Repeated-Chemical Sensitivity:**
  - `GSE63935` (`66` chemicals × 2 durations sharing Day 16/Day 21 controls): collapsing repeated durations/concentrations per chemical retains `66 >= 8` independent profiles and `5,811` significant co-response edges.
  - `GSE213302` (`20` unique chemicals sharing 1 NSC control): 1:1 contrast-to-chemical (`9,924` edges).
  - `GSE166297` (`5` chemicals × 2 doses sharing 1 control): fails chemical-collapsed independence (`5 < 8`), demonstrating that raw contrast count (`10 >= 8`) was inflated by repeated concentrations of the same 5 chemicals.
- **Training-Only Partition Isolation (`GSE213302` 80/20 chemical-safe split):** `16` training chemicals / `4` held-out chemicals -> `18,160` training-only edges, `partition_isolation_passed = True`, `0` leakage violations.
- **Reference Network Separation:** `data/references/human_neural_reference_network_v1.tsv` (`ESTABLISHED_REFERENCE_INTERACTION`, `24` edges, `30` nodes, `qc_valid = True`) exported separately to `reference_network/`.
- **Quarantined Legacy Run:** `GSE232218` (`3` comparisons) remains `QUARANTINED_EXCLUDED`.

## 3. Updated 271-Comparison Stage 8B Eligibility
- `ELIGIBLE_CROSS_CONDITION_TRAINING_ONLY`: **150** (`GSE63935` × 130 + `GSE213302` × 20; must be learned strictly within training partitions after chemical-safe splitting).
- `BLOCKED_REPEATED_CHEMICAL_DEPENDENCE`: **10** (`GSE166297` × 10).
- `BLOCKED_SCIENTIFIC_INELIGIBLE`: **108** (remaining single-contrast, `< 4` chemical, `NEEDS_REVIEW`, or `EXCLUDE_FROM_SINGLE_CHEMICAL_POOLING` comparisons; within-study `N_bio >= 10` remains `0/271`).
- `QUARANTINED_EXCLUDED`: **3** (`GSE232218` × 3).
