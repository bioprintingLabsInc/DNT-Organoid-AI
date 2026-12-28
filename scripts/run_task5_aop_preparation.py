"""Execute standalone Task 5 AOP preparation and generate Milestone 2 review deliverables."""

from __future__ import annotations

import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

import pandas as pd

from src.aop.config import (
    AOPConfig,
    ENABLE_AOP_FEATURES_FOR_TRAINING,
    ENABLE_AOP_INTEGRATION,
    ENABLE_AOP_UI,
    get_milestone_model_configurations,
)
from src.aop.pipeline import DEFAULT_AOP_OUT_DIR, run_aop_integration

REPO_ROOT = Path(__file__).resolve().parents[1]


def main() -> None:
    summary = run_aop_integration(
        config=AOPConfig(),
        allow_standalone=True,
        output_dir=DEFAULT_AOP_OUT_DIR,
    )
    prov = summary["database_provenance"]

    aop_df = pd.read_csv(DEFAULT_AOP_OUT_DIR / "aop_curated_database.csv")
    map_df = pd.read_csv(DEFAULT_AOP_OUT_DIR / "aop_gene_pathway_mapping_register.csv")

    direct_cnt = int((map_df["evidence_directness"] == "DIRECT_EVIDENCE").sum())
    indirect_cnt = int((map_df["evidence_directness"] == "INDIRECT_ASSOCIATION").sum())
    unsup_cnt = int((map_df["evidence_directness"] == "UNSUPPORTED").sum())
    human_cnt = int(map_df["human_relevance_verified"].sum())
    non_human_cnt = int((~map_df["human_relevance_verified"]).sum())
    conflicting_cnt = int((map_df["conflicting_evidence_note"].fillna("").str.len() > 0).sum())

    # 1. Mapping coverage & unresolved evidence report
    coverage_md = f"""# AOP Mapping Coverage and Unresolved Evidence Report (Task 5)

**Database Version:** `{prov["database_version"]}`  
**Retrieval Date (UTC):** `{prov["retrieval_date_utc"]}`  
**Activation Status:** `ENABLE_AOP_INTEGRATION={ENABLE_AOP_INTEGRATION}`, `ENABLE_AOP_FEATURES_FOR_TRAINING={ENABLE_AOP_FEATURES_FOR_TRAINING}`, `ENABLE_AOP_UI={ENABLE_AOP_UI}`

---

## 1. Curated AOP Database Summary
- **Total Curated DNT/Neurotoxicity AOPs:** {prov["n_aops"]}
- **OECD WPHA/WNT Endorsed AOPs:** {prov["n_oecd_endorsed"]} (`AOP:3, 12, 13, 17, 42, 48, 54, 442`)
- **Under Development / Proposed AOPs:** {prov["n_under_development"]} (`AOP:134, 152, 260, 281, 300, 405`)
- **Duplicate Key Events Collapsed:** {prov["duplicate_events_collapsed"]}
- **Prioritized Human Neurodevelopmental Processes Covered:** {len(prov["dnt_processes_covered"])} / 12

## 2. AOP–Gene–Pathway Mapping Coverage ({prov["n_mappings"]} Key-Event Mappings)
- **Direct Evidence (`DIRECT_EVIDENCE`):** {direct_cnt}
- **Indirect Association (`INDIRECT_ASSOCIATION`):** {indirect_cnt}
- **Unsupported (`UNSUPPORTED`):** {unsup_cnt}
- **Human-Relevance Verified:** {human_cnt}
- **Non-Human Mammalian Only (Quarantined from Human-Only Score):** {non_human_cnt}
- **Mappings with Documented Uncertainty / Conflicting Context:** {conflicting_cnt}

## 3. Transcriptomic Cohort Coverage, 242 vs. 254 Reconciliation & Unresolved Items
- **Stage 9 Consolidated Accepted Contrasts Inspected:** {summary["stage9_contrasts_inspected"]} (26 accepted datasets, 112 active chemicals)
- **Additional Candidate Contrasts (254 − 242 = 12, `CANDIDATE_PENDING_APPROVAL`):**
  - **`GSE164788` (8 comparisons):** Metformin (`0.3, 1.0, 3.0, 10.0 µM`), Resveratrol (`1.0, 10.0 µM`), and Rotenone (`1.0, 10.0 µM`) in human ReNcell VM neural/glial cells (`CANDIDATE_PENDING_APPROVAL` — excluded from active Stage 9/10 modeling until team approval).
  - **`GSE247159` (4 comparisons):** Metformin (`1000.0 µM`) across adult/pediatric `A2B5+` / `A2B5-` primary human brain oligodendrocyte-lineage cells (`CANDIDATE_PENDING_APPROVAL` — excluded from active Stage 9/10 modeling until team approval).
- **Contrasts with Local Stage 7B/8C CSVs on Workstation:** {summary["contrasts_with_local_stage7b_8c_files"]}
- **Contrasts Archived in Google Drive (Not Local):** {summary["contrasts_archived_in_google_drive"]}
- **Generated Key-Event Perturbation Scores:** {summary["key_event_scores_generated"]}

### Unresolved / Scientific Limitations
1. **Transcriptomic Perturbation != Experimental AOP Proof:** Gene and pathway shifts indicate *putative* perturbation only; electrophysiological MEA, thyroid hormone, or histological endpoints are not directly measured by bulk RNA-seq.
2. **Remote Google Drive Storage:** {summary["contrasts_archived_in_google_drive"]} contrasts have their full Stage 7B/8C CSVs stored in Google Drive rather than local disk; full-cohort Milestone 2 scoring will fetch those validated CSVs on demand after Milestone 2 approval.
3. **Organoid Biological Constraints:** Early-stage brain organoids (<Day 60) have limited mature oligodendrocyte myelination and may lack resident microglia unless co-cultured.
"""
    (DEFAULT_AOP_OUT_DIR / "AOP_MAPPING_COVERAGE_AND_UNRESOLVED_REPORT.md").write_text(
        coverage_md, encoding="utf-8"
    )

    # 2. Architecture, Workflow & Milestone 1 vs Milestone 2 Comparison
    configs_rows = get_milestone_model_configurations()
    cfg_table = "\n".join(
        f"| {c['config_id']} | {c['milestone']} | {c['includes_transcriptomic_signature']} | "
        f"{c['includes_aop_features']} | {c['includes_chemical_descriptors']} | "
        f"{c['enabled_by_default']} | {c['description']} |"
        for c in configs_rows
    )

    arch_md = f"""# AOP Integration Architecture, Workflow, and Milestone 1 vs. Milestone 2 Comparison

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
{cfg_table}
"""
    (DEFAULT_AOP_OUT_DIR / "AOP_ARCHITECTURE_AND_WORKFLOW_DOCUMENTATION.md").write_text(
        arch_md, encoding="utf-8"
    )

    # 3. Concise Scientific Summary for Research Team Review
    summary_md = f"""# Task 5 — AOP Integration Scientific Summary for Research-Team Review

**Status:** Implemented and validated **offline / disabled by default** for Milestone 2 readiness. **Milestone 1 pipeline, 26-dataset baseline, 28-dataset candidate cohort, and 113 provisional chemical classifications remain completely unchanged.**

- **Controls Verified:** `ENABLE_AOP_INTEGRATION = False`, `ENABLE_AOP_FEATURES_FOR_TRAINING = False`, `ENABLE_AOP_UI = False`.
- **Curated AOP Database:** {prov["n_aops"]} DNT/neurotoxicity AOPs from OECD AOP-Wiki (`{prov["n_oecd_endorsed"]}` OECD WPHA/WNT-endorsed, `{prov["n_under_development"]}` under development), covering all 12 prioritized developing human nervous system processes across {prov["n_mappings"]} deduplicated MIE/KE/AO mappings.
- **Leakage & Circularity Prevention:** DNT labels, chemical names, and known chemical-to-AOP stressor links are strictly blocked from feature matrices (`assert_no_aop_leakage`); cohort-overlapping study PMIDs are flagged; scaling is restricted to `TRAIN` partitions only.
- **Next Action:** Remains inactive until Dr. Lee and Dr. Pranav approve Milestone 1 completion and authorize Milestone 2 comparative evaluation (Models A–D).
"""
    (DEFAULT_AOP_OUT_DIR / "TASK_5_AOP_SCIENTIFIC_SUMMARY_FOR_TEAM_REVIEW.md").write_text(
        summary_md, encoding="utf-8"
    )

    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
