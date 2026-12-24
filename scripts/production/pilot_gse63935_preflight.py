import json
from pathlib import Path
import pandas as pd

from src.pipeline.models import AnalysisRunConfig
from src.pipeline.orchestrator import run_governed_pipeline

REPO_ROOT = Path(r"C:\Projects\DNT-Organoid-AI")
OUT_BASE = Path(r"C:\Users\chari\.gemini\antigravity\brain\64a0e34a-e52d-4a62-a167-086760a30bf9\scratch\gse63935_real_pilot")
OUT_BASE.mkdir(parents=True, exist_ok=True)

full_meta = json.loads((REPO_ROOT / "data" / "metadata" / "GSE63935_canonical_metadata.json").read_text(encoding="utf-8"))

targets = [
    "cyclopamine_5.0uM_day_16",
    "cyclopamine_5.0uM_day_21",
    "cytarabine__ara_c__5.0uM_day_16",
    "arsenic_5.0uM_day_16",
    "meropenem_5.0ug/mL_day_21",
]
keep_rels = [
    r for r in full_meta["treatment_control_relationships"]
    if any(t in r["relationship_id"] for t in targets)
]
assert len(keep_rels) == 5, f"Expected 5 relationships, got {[r['relationship_id'] for r in keep_rels]}"

keep_cids = set()
for r in keep_rels:
    keep_cids.update(r["treatment_condition_ids"])
    keep_cids.update(r["matched_control_condition_ids"])

pilot_meta = json.loads(json.dumps(full_meta))
pilot_meta["conditions"] = [c for c in full_meta["conditions"] if c["condition_id"] in keep_cids]
pilot_meta["exposures"] = [e for e in full_meta["exposures"] if e["condition_id"] in keep_cids]
pilot_meta["samples"] = [s for s in full_meta["samples"] if s["condition_id"] in keep_cids]
pilot_meta["treatment_control_relationships"] = keep_rels
keep_sids = [s["sample_id"] for s in pilot_meta["samples"]]
pilot_meta["sequencing_assays"][0]["sample_ids"] = keep_sids

kept_entity_ids = (
    {s["study_id"] for s in pilot_meta["studies"]}
    | {e["experiment_id"] for e in pilot_meta["experiments"]}
    | {b["biological_source_id"] for b in pilot_meta["biological_sources"]}
    | {o["organoid_context_id"] for o in pilot_meta["organoid_contexts"]}
    | {c["condition_id"] for c in pilot_meta["conditions"]}
    | {e["exposure_id"] for e in pilot_meta["exposures"]}
    | {s["sample_id"] for s in pilot_meta["samples"]}
    | {r["relationship_id"] for r in pilot_meta["treatment_control_relationships"]}
    | {a["assay_id"] for a in pilot_meta["sequencing_assays"]}
    | {a["asset_id"] for a in pilot_meta["input_data_assets"]}
)
pilot_meta["provenance"] = [p for p in full_meta["provenance"] if p.get("entity_id") in kept_entity_ids]

df = pd.read_csv(REPO_ROOT / "data" / "raw" / "GSE63935" / "GSE63935_log2tpm_matrix.tsv.gz", sep="\t")
print(f"Full matrix genes: {len(df)}, selected samples: {len(keep_sids)}")
sub_df = df[["Geneid"] + keep_sids]
pilot_tsv = OUT_BASE / "gse63935_real_pilot_19084_log2tpm.tsv"
sub_df.to_csv(pilot_tsv, sep="\t", index=False)
pilot_meta["input_data_assets"][0]["source_file_identifier_or_reference"]["original_value"] = str(pilot_tsv)
pilot_meta["input_data_assets"][0]["source_file_identifier_or_reference"]["normalized_value"] = str(pilot_tsv)

res = run_governed_pipeline(
    AnalysisRunConfig(
        dataset_id="GSE63935",
        input_path=pilot_tsv,
        canonical_metadata=pilot_meta,
        output_base_dir=OUT_BASE / "runs",
        timeout_seconds=600,
        enable_processed_execution=True,
        enable_stage8c=True,
        enable_stage8d=True,
        collision_disposition={
            "decision": "EXCLUDE_COLLIDING_FEATURES",
            "rationale": "Real 5-contrast 19,084-gene preflight pilot",
        },
    ),
    mock_deseq2_runner=None,
    mock_gsea_runner=None,
)

print("Overall status:", res.manifest.overall_status)
print("Run dir:", res.canonical_output_dir)
for sid, rec in res.stage_records.items():
    print(f"Stage {sid}: {rec.status} | metrics={rec.metrics} | warnings={rec.warnings} | errors={rec.errors}")

ev = json.loads(res.artifacts["statistical_design_evidence.json"].read_text(encoding="utf-8"))
print("Eligible contrasts in design evidence:", [(c["contrast_id"], c["design_formula"], c["covariates_included"], c["analysis_method"], c["test_statistic_type"]) for c in ev["contrasts"]])
print("Blocked contrasts in design evidence:", [(c["contrast_id"], c["status"], c["design_formula"], c["design_rationale"]) for c in ev["blocked_contrasts"]])
