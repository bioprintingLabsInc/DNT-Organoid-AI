# Stage 8B Integration and Scientific Validation Report (Corrected)

**Validated Run ID:** `RUN_STAGE8B_VALIDATED_20261218_021428`  
**Scope:** Full-universe BH FDR correction, chemical-collapsed independence gating, unified orchestrator/preflight/standalone rules, Stage 8A provenance verification, bootstrap stability, `scipy` reference verification, and frozen-network inference for future user submissions.

## 1. Corrections Applied
1. **Full-Universe BH FDR ([cross_condition.py](file:///C:/Projects/DNT-Organoid-AI/src/features/coresponse/cross_condition.py), [within_study.py](file:///C:/Projects/DNT-Organoid-AI/src/features/coresponse/within_study.py)):** Vectorized BH FDR across all `M = G*(G-1)/2` finite gene pairs (`1,999,000` pairs for `2,000` genes) before filtering by `|r| >= 0.7` and `FDR <= 0.05`.
2. **Repeated-Chemical & Shared-Control Dependence:** Default `min_chemicals = 8` and `collapse_repeated_chemicals = True` (median per `compound_id`) enforced uniformly across `cross_condition.py`, [orchestrator.py](file:///C:/Projects/DNT-Organoid-AI/src/pipeline/orchestrator.py), [preflight.py](file:///C:/Projects/DNT-Organoid-AI/src/pipeline/preflight.py), and [run_stage8b_cross_condition_validation.py](file:///C:/Projects/DNT-Organoid-AI/scripts/production/run_stage8b_cross_condition_validation.py).
3. **Frozen Submission Projection ([runner.py](file:///C:/Projects/DNT-Organoid-AI/src/features/coresponse/runner.py), [models.py](file:///C:/Projects/DNT-Organoid-AI/src/pipeline/models.py), [orchestrator.py](file:///C:/Projects/DNT-Organoid-AI/src/pipeline/orchestrator.py)):** `apply_frozen_coresponse_network` projects new submissions onto a frozen training-derived network (`relearned = False`) without relearning edges.

## 2. Empirical Validation Results & Predefined Acceptance Criteria

| Dataset | Active Register Run ID | Verified Stage 8A Source Run ID (SHA-256 prefix) | Unique Chems | Edges (`|r|>=0.7`, full BH `FDR<=0.05`) | Max FDR (`scipy` diff) | Topology Nodes (Modules) | Deterministic SHA-256 | Bootstrap Mean Jaccard (5x80%) | 80/20 Partition Isolation / Frozen Proj | Disposition |
|---|---|---|---:|---:|---|---:|---|---|---|
| **GSE63935** | `RUN_20261209_180407_GSE63935_COMPLETE_0d981142` | `RUN_20261208_045655_GSE63935_53e3e750` (`9283fef6`) | 66 | 5,811 | `2.10e-08` (`3.31e-24`) | 728 (15) | `True` (`118ebe06`) | `0.5180` (min `0.4032`) | `PASS` (0 viol; frozen `relearned=False`, `874` edges) | **VALIDATED (Pending Approval)** |
| **GSE213302** | `RUN_20261211_170517_GSE213302_RECOVERY_839dda35` | `RUN_20261201_233112_GSE213302_5abf5d17` (`84088601`) | 20 | 6,188 | `0.0492` (`6.94e-18`) | 1,029 (92) | `True` (`c12372a9`) | `0.4079` (min `0.3207`) | `PASS` (0 viol; frozen `relearned=False`) | **VALIDATED (Pending Approval)** |
| **GSE166297** | `RUN_20261130_003542_GSE166297_dc34efac` | `RUN_20261130_003542_GSE166297_dc34efac` (`8fc9a9e5`) | 5 | 0 | — | — | — | — | — | **INELIGIBLE (`INSUFFICIENT_CHEMICALS`: 5 < 8)** |

- **Reference Network:** `data/references/human_neural_reference_network_v1.tsv` (`ESTABLISHED_REFERENCE_INTERACTION`, `24` edges, `30` nodes, `qc_valid = True`) kept strictly separate.
- **271-Comparison Register:** `150` `VALIDATED_PENDING_APPROVAL_CROSS_CONDITION_TRAINING_ONLY`, `10` `BLOCKED_REPEATED_CHEMICAL_DEPENDENCE`, `108` `BLOCKED_SCIENTIFIC_INELIGIBLE`, `3` `QUARANTINED_EXCLUDED` (`GSE232218`).
